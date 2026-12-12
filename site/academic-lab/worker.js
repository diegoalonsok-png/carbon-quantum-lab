"use strict";
let runtime;
async function init(){
 if(!runtime) runtime=(async()=>{importScripts("https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide.js");const py=await loadPyodide({indexURL:"https://cdn.jsdelivr.net/pyodide/v0.27.7/full/"});const r=await fetch("academic_checks.py");if(!r.ok)throw Error("Python source HTTP "+r.status);py.globals.set("source_code",await r.text());await py.runPythonAsync("import json\nnamespace = {'__name__': 'academic_checks'}\nexec(compile(source_code, 'academic_checks.py', 'exec'), namespace)");return py;})().catch(e=>{runtime=null;throw e});
 return runtime;
}
self.onmessage=async e=>{try{const py=await init();py.globals.set("payload",JSON.stringify(e.data));const result=await py.runPythonAsync("request=json.loads(payload)\nresult=namespace['self_test']() if request['case']=='self-test' else namespace['check'](request['case'],request['params'])\njson.dumps(result,indent=2,allow_nan=False)");self.postMessage({ok:true,result});}catch(e){self.postMessage({ok:false,error:String(e)});}};
