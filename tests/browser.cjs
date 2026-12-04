// Optional UI acceptance test. Run against a disposable ASTRA_DATA workspace.
const assert = require('node:assert/strict');
const { chromium } = require(process.env.PLAYWRIGHT_MODULE || 'playwright');
(async () => {
  const browser = await chromium.launch({executablePath:process.env.CHROME_PATH || undefined, headless:true});
  let bridge;
  try {
    const page=await browser.newPage({viewport:{width:1366,height:768}});
    if(process.env.ASTRA_TEST_STREAM) {
      const {spawn}=require('node:child_process');
      const {createInterface}=require('node:readline');
      bridge=spawn(process.env.ASTRA_PYTHON||'python',['tests/transport.py'],{stdio:['pipe','pipe','inherit']});
      let counter=0;
      const pending=new Map();
      createInterface({input:bridge.stdout}).on('line',line=>{
        const r=JSON.parse(line); pending.get(r.id)(r); pending.delete(r.id);
      });
      await page.route('http://127.0.0.1:18765/**',async route=>{
        const req=route.request(), id=++counter;
        const reply=new Promise(resolve=>pending.set(id,resolve));
        bridge.stdin.write(JSON.stringify({id,method:req.method(),path:new URL(req.url()).pathname,
          token:req.headers()['x-astra-token'],body:req.postData()||''})+'\n');
        const r=await reply;
        if(r.error)throw Error(r.error);
        await route.fulfill({status:r.status,contentType:r.type,body:Buffer.from(r.body,'base64')});
      });
    }
    const errors=[];
    page.on('pageerror',e=>errors.push(e.message));
    await page.goto(process.env.ASTRA_TEST_URL || 'http://127.0.0.1:18765');
    await page.getByRole('heading',{name:'Mission control'}).waitFor();
    await page.getByRole('button',{name:'Open training',exact:true}).click();
    await page.getByRole('button',{name:'View benchmark'}).click();
    await page.getByText(/2 \/ 4 injected/).waitFor();
    await page.getByRole('button',{name:'Analyze archived observation'}).click();
    await page.getByRole('button',{name:'TIC 261136679',exact:true}).first().waitFor({timeout:60000});
    await page.getByRole('button',{name:'TIC 261136679',exact:true}).first().click();
    await page.getByRole('heading',{name:'Phase-folded light curve'}).waitFor();
    assert.equal(await page.locator('canvas').count(),4);
    await page.getByText(/Within the 2% tolerance/).waitFor();
    await page.locator('#raw canvas').hover();
    await page.mouse.wheel(0,-160);
    await page.getByRole('button',{name:'Reset view'}).first().click();
    await page.getByLabel('Evidence, competing hypotheses, or rejection reason').fill('Five covered dips inspected in the archived observation.');
    await page.getByLabel('Inspect each covered transit').check();
    await page.getByLabel('Review decision').selectOption('Requires investigation');
    await page.getByRole('button',{name:'Save review'}).click();
    await page.getByText('Review saved.').waitFor();
    await page.getByRole('button',{name:'Test a second period'}).click();
    await page.getByText(/Masked search · next strongest period/).waitFor({timeout:45000});
    for (const kind of ['PDF','CSV','JSON']) {
      const link=page.getByRole('link',{name:'Download '+kind});
      const response=await link.evaluate(async a=>{
        const r=await fetch(a.href);
        if(a.href.endsWith('/pdf'))return [r.status,await (await r.blob()).slice(0,4).text()];
        return [r.status,await r.text()];
      });
      assert.equal(response[0],200);
      if(kind==='PDF')assert.equal(response[1],'%PDF');
      if(kind==='JSON')assert.equal(JSON.parse(response[1]).checks.length,1);
      if(kind==='CSV')assert(response[1].includes('time_BTJD_days'));
    }
    await page.getByRole('button',{name:'Candidate explorer'}).click();
    await page.getByLabel('Search TIC').fill('0000000000');
    await page.getByText('No observations match this view.').waitFor();
    await page.getByLabel('Search TIC').fill('261136679');
    await page.getByRole('button',{name:'TIC 261136679'}).first().waitFor();
    await page.getByRole('button',{name:'Settings',exact:true}).click();
    await page.getByLabel('CPU budget').selectOption('Low');
    await page.getByRole('button',{name:'Save settings'}).click();
    await page.getByText('Settings saved.').waitFor();
    await page.getByRole('button',{name:'Light theme'}).click();
    assert(await page.locator('html.light').count());
    await page.setViewportSize({width:390,height:844});
    await page.getByRole('button',{name:'Mission control',exact:true}).click();
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=window.innerWidth));
    assert.deepEqual(errors,[]);
    console.log('Browser acceptance passed: navigation, real-data training, charts, review, exports, filtering, settings, theme, narrow layout.');
  } finally { await browser.close(); if(bridge)bridge.stdin.end(); }
})().catch(e=>{console.error(e);process.exitCode=1;});
