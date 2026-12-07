"""Prospective grouped-concentration comparison from authors' tabulated rates."""
from pathlib import Path
import os,json,hashlib,time,importlib.metadata,platform,traceback
from datetime import datetime,timezone
os.environ.setdefault('JULIA_PKG_OFFLINE','true')
os.environ.setdefault('PYTHON_JULIAPKG_OFFLINE','yes')
os.environ.setdefault('JULIA_NUM_THREADS','1')
import numpy as np
from scipy.optimize import least_squares

B=Path(__file__).resolve().parent
R=B/'resultados'
PROTO=B.parent/'PROTOCOLO_NOVO_TESTE.md'
SHA=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
MODELS={'Monod':2,'Haldane':3,'Aiba':3,'Luong':4}
SEEDS=[42,43,44]

def clean(v):
    if isinstance(v,dict):return {str(k):clean(x) for k,x in v.items()}
    if isinstance(v,(list,tuple,np.ndarray)):return [clean(x) for x in v]
    if isinstance(v,(np.bool_,)):return bool(v)
    if isinstance(v,(np.integer,)):return int(v)
    if isinstance(v,(float,np.floating)):return float(v) if np.isfinite(v) else None
    return v

def save(p,v):
    p.parent.mkdir(parents=True,exist_ok=True)
    temp=p.with_suffix(p.suffix+'.tmp')
    temp.write_text(json.dumps(clean(v),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    temp.replace(p)

def metric(y,p):
    y=np.asarray(y,float);p=np.asarray(p,float)
    if not np.isfinite(p).all():return dict(rmse=None,mae=None,nonfinite=True)
    return dict(rmse=float(np.sqrt(np.mean((p-y)**2))),mae=float(np.mean(np.abs(p-y))),nonfinite=False)

def fn(name,x,p):
    x=np.asarray(x,float);a,k=p[:2]
    with np.errstate(all='ignore'):
        if name=='Monod':return a*x/(k+x)
        if name=='Haldane':return a*x/(k+x+x*x/p[2])
        if name=='Aiba':return a*x/(k+x)*np.exp(-x/p[2])
        if name=='Luong':return a*x/(k+x)*np.maximum(1-x/p[2],0)**p[3]
    raise ValueError(name)

def diagnostics(pred,x,y):
    z=np.linspace(0,1.05*max(x),2001)
    with np.errstate(all='ignore'):v=np.asarray(pred(z),float).reshape(-1)
    if len(v)==1:v=np.full_like(z,float(v[0]))
    finite=v.shape==z.shape and bool(np.isfinite(v).all())
    cap=max(2*max(y),max(y)+.05)
    return dict(finite=finite,nonnegative=finite and float(v.min())>=-1e-8,
      amplitude_ok=finite and float(v.max())<=cap,cap=float(cap),domain=[0,float(z[-1])],
      minimum=float(v.min()) if finite else None,maximum=float(v.max()) if finite else None,
      peak_x=float(z[int(np.argmax(v))]) if finite else None,continuous_validity_proved=False)

def ok(d):return all(d[k] for k in ['finite','nonnegative','amplitude_ok'])

def classic_fit(name,x,y):
    n=MODELS[name]
    lo=np.array([1e-5,1e-4]+([1e-4] if n>=3 else [])+([.05] if n==4 else []))
    hi=np.array([10.,100.]+([100.] if n>=3 else [])+([5.] if n==4 else []))
    if name=='Luong':lo[2]=float(max(x))*(1+1e-6)
    initial=[max(y)*1.5,np.median(x)]+([max(x)*1.5] if n>=3 else [])+([1.] if n==4 else [])
    starts=[np.clip(initial,lo*1.001,hi*.999)]
    rng=np.random.default_rng(42)
    starts.extend(np.exp(rng.uniform(np.log(lo),np.log(hi),size=(15,n))))
    attempts=[];valid=[];scale=max(float(np.max(np.abs(y))),1e-8)
    for j,start in enumerate(starts):
        try:
            fit=least_squares(lambda p:(fn(name,x,p)-y)/scale,start,bounds=(lo,hi),max_nfev=3000,x_scale='jac')
            p=fit.x;pred=lambda z:fn(name,z,p);d=diagnostics(pred,x,y)
            sse=float(np.sum((fn(name,x,p)-y)**2))
            rec=dict(initialization=j,parameters=p,sse=sse,success_flag=bool(fit.success),
              admissible=bool(np.isfinite(sse) and ok(d)),diagnostic=d,
              boundary_indices=sorted(set(np.where((p-lo)<=1e-5*np.maximum(lo,1e-8))[0].tolist()+
                np.where((hi-p)<=1e-5*hi)[0].tolist())))
            attempts.append(rec)
            if rec['admissible']:valid.append(rec)
        except Exception as exc:attempts.append(dict(initialization=j,failed=True,error=repr(exc)))
    if not valid:return dict(failed=True,error='No admissible classical fit',attempts=attempts)
    best=min(valid,key=lambda a:a['sse']);p=np.asarray(best['parameters'])
    return dict(failed=False,parameters=p,coefficient_count=n,attempts=attempts,
      selected_initialization=best['initialization'],success_flag=best['success_flag'],
      boundary_indices=best['boundary_indices'],diagnostic=best['diagnostic'])

def pysr_fit(x,y,xall,seed,folder,PySRRegressor):
    model=PySRRegressor(niterations=80,populations=12,maxsize=25,precision=64,
      parallelism='serial',deterministic=True,random_state=seed,progress=False,verbosity=0,
      model_selection='best',binary_operators=['+','-','*','/','^'],unary_operators=['square','exp'],
      constraints={'^':(10,1),'exp':10},output_directory=str(folder/'pysr_runs'))
    model.fit(x[:,None],y/x,weights=(x/max(x))**2)
    frame=model.equations_.copy();accepted=[];diags=[]
    def make_pred(f):
        def pred(z):
            z=np.asarray(z,float).reshape(-1)
            with np.errstate(all='ignore'):
                g=np.asarray(f(z[:,None]),float).reshape(-1)
                if len(g)==1:g=np.full_like(z,float(g[0]))
                return z*g
        return pred
    for _,row in frame.iterrows():
        try:d=diagnostics(make_pred(row['lambda_format']),x,y);accepted.append(ok(d));diags.append(d)
        except Exception as exc:accepted.append(False);diags.append(dict(error=repr(exc)))
    frame['admissible']=accepted;good=frame[frame.admissible]
    if good.empty:
        frame['selected']=False
        frame.drop(columns=['lambda_format'],errors='ignore').to_csv(folder/'candidatas.csv',index=False)
        return dict(failed=True,error='No admissible retained expression')
    eligible=good[good.loss<=1.5*float(good.loss.min())]
    index=eligible.score.astype(float).idxmax();row=frame.loc[index];frame['selected']=frame.index==index
    frame.drop(columns=['lambda_format'],errors='ignore').to_csv(folder/'candidatas.csv',index=False)
    pred=make_pred(row['lambda_format'])
    return dict(failed=False,equation_normalized_x='x*('+str(row['sympy_format']).replace('x0','x')+')',
      complexity_g=int(row.complexity),loss=float(row.loss),score=float(row.score),
      selected_index=int(index),predictions_mu_h_1=pred(xall),train=metric(y,pred(x)),
      diagnostic=diagnostics(pred,x,y),candidate_count=len(frame),admissible_count=len(good))

def main():
    data=json.loads((B/'dados_conferidos.json').read_text(encoding='utf-8'))
    assert SHA(B/'fonte_original.xlsx')==data['source_sha256']
    versions={n:importlib.metadata.version(n) for n in ['numpy','scipy','sympy','pysr','pandas']}
    manifest=dict(started_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=SHA(PROTO),
      script_sha256=SHA(__file__),extraction_sha256=SHA(B/'extrair_fonte.py'),
      data_sha256=SHA(B/'dados_conferidos.json'),workbook_sha256=SHA(B/'fonte_original.xlsx'),
      python=platform.python_version(),versions=versions,seeds=SEEDS,iterations=80,
      expected_searches=36,expected_classical_fits=48,split='leave one concentration group out')
    mp=R/'manifesto_antes_dos_ajustes.json'
    if mp.exists():
        previous=json.loads(mp.read_text(encoding='utf-8'))
        for k in ['protocol_sha256','script_sha256','extraction_sha256','data_sha256','workbook_sha256']:
            assert previous[k]==manifest[k],f'Manifest changed: {k}'
        manifest=previous
    else:save(mp,manifest)
    print('MANIFEST_SAVED_IMPORTING_PYSR',flush=True)
    try:from pysr import PySRRegressor
    except Exception as exc:
        save(R/'falha_ambiente.json',dict(error=repr(exc),traceback=traceback.format_exc(),scientific_result=False));raise
    total=0;failed=0;tick_all=time.perf_counter()
    for strain in ['EM42','EM42_deltaDelta']:
        points=[p for p in data['points'] if p['strain']==strain]
        x=np.array([p['S0_g_L'] for p in points]);y=np.array([p['mu_mean_h_1'] for p in points])
        assert len(x)==6 and np.array_equal(x,[.1,.25,.5,1.,2.,10.])
        for held in range(6):
            train=np.arange(6)!=held;folder=R/strain/f'loo_{held+1:02}';folder.mkdir(parents=True,exist_ok=True)
            meta=dict(strain=strain,held_index=held,held_S0_g_L=float(x[held]),train_S0_g_L=x[train],
              held_mu_h_1=float(y[held]),train_mu_h_1=y[train],
              extrapolation=bool(x[held]<min(x[train]) or x[held]>max(x[train])),protocol_sha256=manifest['protocol_sha256'])
            cp=folder/'classicos.json'
            if not cp.exists():
                models=[]
                for name in MODELS:
                    tick=time.perf_counter()
                    try:
                        r=classic_fit(name,x[train],y[train]);r['model']=name
                        if not r['failed']:
                            p=fn(name,x,r['parameters']);r.update(predictions_mu_h_1=p,
                              train=metric(y[train],p[train]),evaluation=metric(y[~train],p[~train]))
                    except Exception as exc:r=dict(model=name,failed=True,error=repr(exc))
                    r['duration_seconds']=time.perf_counter()-tick;models.append(r)
                refs=dict(mean_predictions_mu_h_1=np.full_like(x,float(y[train].mean())),
                  linear_flat_predictions_mu_h_1=np.interp(x,x[train],y[train]))
                save(cp,dict(**meta,models=models,references=refs))
            for seed in SEEDS:
                fs=folder/f'semente_{seed}';fs.mkdir(exist_ok=True);dest=fs/'resultado.json'
                if dest.exists():total+=1;continue
                print('START',strain,held+1,seed,flush=True);tick=time.perf_counter()
                try:
                    result=pysr_fit(x[train],y[train],x,seed,fs,PySRRegressor)
                    if not result['failed']:
                        p=np.array(result['predictions_mu_h_1']);result['evaluation']=metric(y[~train],p[~train])
                except Exception as exc:result=dict(failed=True,error=repr(exc),traceback=traceback.format_exc())
                result.update(**meta,seed=seed,duration_seconds=time.perf_counter()-tick)
                save(dest,result);total+=1;failed+=int(result['failed'])
                save(R/'progresso.json',dict(completed=total,expected=36,failures=failed,elapsed_seconds=time.perf_counter()-tick_all))
                print('DONE',total,'/36',result['failed'],flush=True)
    save(R/'execucao_concluida.json',dict(completed=total,expected=36,failures=failed,
      elapsed_seconds=time.perf_counter()-tick_all,ended_utc=datetime.now(timezone.utc).isoformat()))

if __name__=='__main__':main()
