"""Exercise the production HTTP handler over an in-memory stream for browser CI."""
import base64
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import threading
from types import SimpleNamespace
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
temp=tempfile.TemporaryDirectory()
os.environ["ASTRA_DATA"]=temp.name
from app import Handler
from astra import jobs,store

class Wire:
    def __init__(self,data):
        self.reader=io.BytesIO(data)
        self.reply=io.BytesIO()
    def makefile(self,*args): return self.reader
    def sendall(self,data): self.reply.write(data)

def main():
    store.init()
    stop=threading.Event()
    worker=threading.Thread(target=jobs.worker,args=(stop,),daemon=True)
    worker.start()
    server=SimpleNamespace(server_port=18765,token="browser-test-session")
    for line in sys.stdin:
        q=json.loads(line)
        try:
            body=q.get("body","").encode()
            request=(f"{q['method']} {q['path']} HTTP/1.1\r\nHost: 127.0.0.1:18765\r\n"
                     f"X-Astra-Token: {q.get('token','')}\r\nContent-Length: {len(body)}\r\nConnection: close\r\n\r\n").encode()+body
            wire=Wire(request)
            Handler(wire,("127.0.0.1",1),server)
            head,data=wire.reply.getvalue().split(b"\r\n\r\n",1)
            lines=head.decode().split("\r\n")
            headers=dict(line.split(": ",1) for line in lines[1:])
            out=dict(id=q["id"],status=int(lines[0].split()[1]),type=headers["Content-Type"],body=base64.b64encode(data).decode())
        except Exception as exc: out=dict(id=q["id"],error=str(exc))
        print(json.dumps(out),flush=True)
    stop.set()
    worker.join(timeout=3)
    temp.cleanup()

if __name__=="__main__": main()
