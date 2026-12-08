// One targeted read-only DOM diagnostic after packaged verifier horizontal_overflow.
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {createRequire} from 'node:module';
const req=createRequire(import.meta.url);
const {chromium}=req('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/playwright');
const base='C:/Users/CYZ20/.codex/plugins/cache/openai-curated-remote/data-analytics/0.2.10-13ceeea1f599/skills/build-report/scripts/';
const {buildPortableArtifact}=await import(pathToFileURL(base+'build_portable_artifact.mjs'));
const {resolveChromiumExecutable}=await import(pathToFileURL(base+'portable_browser_helpers.mjs'));
const folder=resolve('reports/HUMAN-CD8-EVIDENCE-INTEGRATION-01');
const diagnostic=folder+'/layout_diagnostic_not_delivery.html';
writeFileSync(diagnostic,buildPortableArtifact(JSON.parse(readFileSync(folder+'/artifact.json','utf8'))));
const browser=await chromium.launch({headless:true,ignoreDefaultArgs:['--hide-scrollbars'],executablePath:resolveChromiumExecutable()});
try {
 const page=await browser.newPage({viewport:{width:1440,height:1000}});
 await page.route(/^https?:/,r=>r.abort());
 await page.goto(pathToFileURL(diagnostic).href);
 await page.waitForSelector('#data-analytics-portable-reader-root h1');
 await page.waitForTimeout(1500);
 const d=await page.evaluate(()=>({width:document.documentElement.clientWidth,scroll:document.documentElement.scrollWidth,
  offenders:[...document.querySelectorAll('body *')].map(e=>({e,r:e.getBoundingClientRect()})).filter(({e,r})=>r.right>document.documentElement.clientWidth+2&&r.width>0&&getComputedStyle(e).position!=='fixed').slice(0,5).map(({e,r})=>({tag:e.tagName,cls:e.className,width:r.width,right:r.right,text:e.textContent.slice(0,120)}))}));
 writeFileSync(folder+'/layout_diagnostic.json',JSON.stringify(d,null,2));
 console.log(JSON.stringify(d));
} finally {await browser.close();}
