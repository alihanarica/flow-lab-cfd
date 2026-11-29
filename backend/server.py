"""Local-only CFD API and static browser front end. Start: python -m backend.server."""
import json, os, re, threading, uuid, zipfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from fastapi import FastAPI,HTTPException,Request
from fastapi.responses import FileResponse,JSONResponse
from fastapi.staticfiles import StaticFiles
from .runner import availability,run_case
ROOT=Path(__file__).resolve().parents[1]
DATA=Path(os.environ.get('FLOWLAB_DATA_DIR',str(ROOT/'runs'))).resolve();DATA.mkdir(parents=True,exist_ok=True)
app=FastAPI(title='Flow Lab CFD',version='2.0.0');pool=ThreadPoolExecutor(max_workers=1);jobs={};lock=threading.Lock()
@app.middleware('http')
async def bounds(request,call_next):
    try: size=int(request.headers.get('content-length','0'))
    except ValueError:return JSONResponse({'detail':'Invalid Content-Length'},status_code=400)
    if size>35*1024*1024:return JSONResponse({'detail':'Request exceeds 35 MB'},status_code=413)
    # No permissive CORS. The API and UI are served from the same local origin.
    return await call_next(request)
@app.get('/api/health')
def health():
    a=availability();return {'engine':'OpenFOAM simpleFoam / kOmegaSST','available':all(a.values()),'executables':a,'version':'2.0.0','localOnlyByDefault':True}

def require_job(jid):
    if not re.fullmatch(r'[a-f0-9]{32}',jid) or jid not in jobs:raise HTTPException(404,'Unknown job')
    return jobs[jid]
@app.post('/api/jobs',status_code=202)
async def create(request:Request):
    if not all(availability().values()):raise HTTPException(503,'OpenFOAM binaries are not available. Use the Docker distribution.')
    d=await request.json()
    if not isinstance(d,dict) or not isinstance(d.get('mesh'),dict) or not isinstance(d.get('params'),dict):raise HTTPException(422,'mesh and params are required')
    with lock:
        if sum(j['status'] in ['queued','running'] for j in jobs.values())>=2:raise HTTPException(429,'One calculation is running; queue is full')
        jid=uuid.uuid4().hex;jobs[jid]={'id':jid,'status':'queued','stage':'queued','detail':'Waiting for local CPU','cancelled':False}
    case=DATA/jid
    def update(**kw):
        with lock:jobs[jid].update(kw)
    def task():
        if jobs[jid]['cancelled']:update(status='cancelled');return
        try:
            update(status='running');r=run_case(case,d['mesh'],d['params'],update,lambda:jobs[jid]['cancelled']);update(status='completed',stage='completed',detail='Converged' if r['converged'] else 'Iteration limit reached; unconverged field',converged=r['converged'])
        except InterruptedError:update(status='cancelled',stage='cancelled')
        except Exception as e:update(status='failed',stage='failed',error=str(e))
    pool.submit(task);return {'id':jid,'status':'queued'}
@app.get('/api/jobs/{jid}')
def status(jid:str):return require_job(jid)
@app.delete('/api/jobs/{jid}')
def cancel(jid:str):
    j=require_job(jid);j['cancelled']=True;return {'id':jid,'cancelled':True}
@app.get('/api/jobs/{jid}/result')
def result(jid:str):
    j=require_job(jid)
    if j['status']!='completed':raise HTTPException(409,'Job not complete')
    return FileResponse(DATA/jid/'result.json',media_type='application/json')
@app.get('/api/jobs/{jid}/case.zip')
def archive(jid:str):
    require_job(jid);folder=DATA/jid;out=DATA/(jid+'.zip')
    with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
        for p in folder.rglob('*'):
            if p.is_file() and not p.is_symlink():z.write(p,str(p.relative_to(folder)))
    return FileResponse(out,filename='flow-lab-openfoam-case.zip')
app.mount('/',StaticFiles(directory=ROOT/'dist',html=True),name='ui')
if __name__=='__main__':
    import uvicorn
    uvicorn.run('backend.server:app',host='127.0.0.1',port=int(os.environ.get('FLOWLAB_PORT','8080')))
