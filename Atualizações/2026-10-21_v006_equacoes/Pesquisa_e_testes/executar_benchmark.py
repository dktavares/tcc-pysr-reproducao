"""Controlled kinetic-equation benchmark; keeps all previous work untouched."""
from pathlib import Path
import os
os.environ.setdefault('JULIA_PKG_OFFLINE','true')
os.environ.setdefault('JULIA_NUM_THREADS','1')
import argparse,hashlib,json,math,time,platform,importlib.metadata
from datetime import datetime,timezone
import numpy as np
from scipy.optimize import least_squares
import sympy as sp

B=Path(__file__).resolve().parent;R=B/'resultados'
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()

def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(tuple,list,np.ndarray)):return [clean(v) for v in x]
    if isinstance(x,np.bool_):return bool(x)
    if isinstance(x,np.integer):return int(x)
    if isinstance(x,(float,np.floating)):return float(x) if np.isfinite(x) else None
    return x

def save(p,x):
    p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(clean(x),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    tmp.replace(p)

def fn(name,x,p):
    a,k=p[:2]
    with np.errstate(all='ignore'):
        if name=='Monod':return a*x/(k+x)
        if name=='Haldane':return a*x/(k+x+x*x/p[2])
        if name=='Aiba':return a*x/(k+x)*np.exp(-x/p[2])
        if name=='Luong':return a*x/(k+x)*np.maximum(1-x/p[2],0)**p[3]
    raise ValueError(name)

PARAMS={'Monod':[.8,.4],'Haldane':[1.2,.4,1.5],
        'Aiba':[1.2,.4,1.5],'Luong':[1.2,.4,6,1.8]}
CONDITIONS=['referencia','poucos_dados','ruido','sem_baixas','combinada','mais_iteracoes','biblioteca_restrita']
GRID=np.sqrt(np.geomspace(.05,5,402)[:-1]*np.geomspace(.05,5,402)[1:])
SUB=np.array([0,3,6,10,13,16,20,23])

def designs():
    out=[]
    for j,(family,params) in enumerate(PARAMS.items()):
        peak=float(np.max(fn(family,np.geomspace(.0001,6,20001),params)))
        for condition in CONDITIONS:
            upper=condition in ('sem_baixas','combinada')
            sparse=condition in ('poucos_dados','combinada')
            noisy=condition in ('ruido','combinada')
            domain=np.geomspace(1.5 if upper else .05,5,24)
            for seed in (42,43,44):
                rng=np.random.default_rng(2026102100+100*j+seed)
                eps=rng.normal(0,.02*peak,24) if noisy else np.zeros(24)
                index=SUB if sparse else np.arange(24)
                x=domain[index];truth=fn(family,x,params);y=truth+eps[index]
                data_id=f'{family}_{condition if condition not in ("mais_iteracoes","biblioteca_restrita") else "referencia"}_{seed}'
                out.append({'id':f'{family}_{condition}_{seed}','data_id':data_id,'family':family,
                            'parameters':params,'condition':condition,'seed':seed,'x':x,'y':y,
                            'truth_train':truth,'noise_sigma':.02*peak if noisy else 0,
                            'noise_seed':2026102100+100*j+seed if noisy else None,
                            'iterations':320 if condition=='mais_iteracoes' else 80,
                            'broad':condition!='biblioteca_restrita','true_peak':peak})
    return out

def metric(y,p):
    p=np.asarray(p,float);y=np.asarray(y,float)
    if not np.isfinite(p).all():return {'rmse':None,'mae':None,'nonfinite':True}
    return {'rmse':float(np.sqrt(np.mean((p-y)**2))),'mae':float(np.mean(np.abs(p-y)))}

def diagnostics(pred,x,y):
    z=np.linspace(0,1.05*max(x),2001)
    with np.errstate(all='ignore'):v=np.asarray(pred(z),float).reshape(-1)
    if len(v)==1:v=np.full_like(z,float(v[0]))
    finite=v.shape==z.shape and bool(np.isfinite(v).all())
    cap=max(2*max(y),max(y)+.05)
    return {'finite':finite,'nonnegative':finite and float(v.min())>=-1e-8,
            'amplitude_ok':finite and float(v.max())<=cap,'cap':float(cap),'domain':[0,float(z[-1])],
            'minimum':float(v.min()) if finite else None,'maximum':float(v.max()) if finite else None,
            'peak_x':float(z[int(np.argmax(v))]) if finite else None,
            'continuous_validity_proved':False}

def eval_record(predict,x,y,family):
    truth=fn(family,GRID,PARAMS[family]);p=predict(GRID)
    inside=(GRID>=min(x))&(GRID<=max(x))
    return {'train_predictions':predict(x),'test_predictions':p,'train':metric(y,predict(x)),
            'test_truth':metric(truth,p),'test_internal':metric(truth[inside],np.asarray(p)[inside]),
            'test_external':metric(truth[~inside],np.asarray(p)[~inside]) if (~inside).any() else None,
            'diagnostic':diagnostics(predict,x,y)}

def classic_fit(name,x,y,seed):
    n=len(PARAMS[name]);lo=np.array([1e-5,1e-4]+([1e-4] if n>=3 else [])+([.05] if n==4 else []))
    hi=np.array([10.,100.]+([100.] if n>=3 else [])+([5.] if n==4 else []))
    if name=='Luong':lo[2]=float(max(x))*(1+1e-6)
    initial=[max(y)*1.5,np.median(x)]+([max(x)*1.5] if n>=3 else [])+([1.] if n==4 else [])
    starts=[np.clip(initial,lo*1.001,hi*.999)]
    rng=np.random.default_rng(seed)
    starts.extend(np.exp(rng.uniform(np.log(lo),np.log(hi),size=(15,n))))
    best=None
    scale=max(float(np.max(np.abs(y))),1e-8)
    for start in starts:
        try:
            result=least_squares(lambda p:(fn(name,x,p)-y)/scale,start,bounds=(lo,hi),max_nfev=3000,x_scale='jac')
            loss=float(np.sum(result.fun**2))
            if np.isfinite(loss) and (best is None or loss<best[0]):best=(loss,result.x,result.success)
        except (ValueError,FloatingPointError):pass
    if best is None:raise RuntimeError('No finite classical fit')
    p=best[1];predict=lambda z:fn(name,np.asarray(z,float),p)
    return p,predict,{'success_flag':bool(best[2]),'boundary_indices':np.where((p-lo)<=1e-5*np.maximum(lo,1e-8))[0].tolist()+np.where((hi-p)<=1e-5*hi)[0].tolist()}

def classify(expr):
    x=sp.Symbol('x0');e=sp.cancel(x*expr)
    try:
        if not e.is_rational_function(x):return {'family':'not_rationally_classified','expression':str(e)}
        a,b=map(lambda z:sp.Poly(z,x),sp.fraction(e))
        if a.degree()==1 and a.nth(0)==0 and b.degree() in (1,2) and b.nth(1)!=0:
            pars={'mu_m':float(a.nth(1)/b.nth(1)),'Ks':float(b.nth(0)/b.nth(1))}
            if b.degree()==2:pars['Ki']=float(b.nth(1)/b.nth(2))
            if all(v>0 for v in pars.values()):return {'family':'Monod' if b.degree()==1 else 'Haldane','parameters':pars,'expression':str(e)}
        return {'family':'other_rational','expression':str(e)}
    except Exception as exc:return {'family':'unclassified','error':str(exc),'expression':str(e)}

def search(case,smoke=False):
    from pysr import PySRRegressor
    folder=(B/'testes_tecnicos' if smoke else R)/case['id']
    x=np.asarray(case['x'],float);y=np.asarray(case['y'],float)
    options={'niterations':1 if smoke else case['iterations'],'populations':2 if smoke else 12,
             'maxsize':25,'precision':64,'parallelism':'serial','deterministic':True,
             'random_state':case['seed'],'progress':False,'verbosity':0,'model_selection':'best',
             'binary_operators':['+','-','*','/']+(['^'] if case['broad'] else []),
             'unary_operators':['square']+(['exp'] if case['broad'] else []),
             'output_directory':str(folder/'pysr_runs')}
    if case['broad']:options['constraints']={'^':(10,1),'exp':10}
    model=PySRRegressor(**options)
    model.fit(x[:,None],y/x,weights=(x/max(x))**2)
    frame=model.equations_.copy();accepted=[];diagn=[]
    for _,row in frame.iterrows():
        f=row['lambda_format']
        def pred(z):
            z=np.asarray(z,float).reshape(-1)
            with np.errstate(all='ignore'):
                g=np.asarray(f(z[:,None]),float).reshape(-1)
                if len(g)==1:g=np.full_like(z,float(g[0]))
                return z*g
        try:
            d=diagnostics(pred,x,y);ok=all(d[k] for k in ('finite','nonnegative','amplitude_ok'))
        except Exception as exc:d={'error':repr(exc)};ok=False
        accepted.append(bool(ok));diagn.append(d)
    frame['admissible']=accepted
    good=frame[frame.admissible]
    if good.empty:raise RuntimeError('No admissible retained expression')
    candidates=good[good.loss<=1.5*float(good.loss.min())]
    selected=candidates.score.astype(float).idxmax();row=frame.loc[selected]
    frame['selected']=frame.index==selected
    folder.mkdir(parents=True,exist_ok=True)
    frame.drop(columns=['lambda_format'],errors='ignore').to_csv(folder/'candidatas.csv',index=False)
    f=row['lambda_format']
    def pred(z):
        z=np.asarray(z,float).reshape(-1)
        with np.errstate(all='ignore'):
            g=np.asarray(f(z[:,None]),float).reshape(-1)
            if len(g)==1:g=np.full_like(z,float(g[0]))
            return z*g
    return {'equation':'x*('+str(row['sympy_format']).replace('x0','x')+')',
            'complexity_g':int(row.complexity),'loss':float(row.loss),'score':float(row.score),
            'family_check':classify(row['sympy_format']),
            'candidate_count':len(frame),'admissible_count':len(good),
            **eval_record(pred,x,y,case['family'])}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--smoke',action='store_true');args=parser.parse_args()
    cases=designs()
    if args.smoke:
        c=cases[0];tick=time.perf_counter();result=search(c,True)
        assert result['diagnostic']['finite']
        for name,p in PARAMS.items():assert np.isfinite(fn(name,GRID,p)).all()
        save(B/'testes_tecnicos/integracao.json',{'passed':True,'duration_seconds':time.perf_counter()-tick,
             'operators_represent_generators':True,'counted_in_main':False})
        print('SMOKE PASSED',flush=True);return
    assert json.loads((B/'testes_tecnicos/integracao.json').read_text())['passed']
    manifest={'started_utc':datetime.now(timezone.utc).isoformat(),'protocol_sha256':sha(B/'PROTOCOLO_PREVIO.md'),
              'script_sha256':sha(__file__),'python':platform.python_version(),
              'versions':{n:importlib.metadata.version(n) for n in ['numpy','scipy','sympy','pysr']},
              'expected_searches':84,'expected_classical_fits':240,'cases':cases,'test_grid':GRID}
    manifest_path=R/'manifesto_antes_das_buscas.json'
    if manifest_path.exists():
        old=json.loads(manifest_path.read_text(encoding='utf-8'))
        assert old['script_sha256']==manifest['script_sha256'] and old['protocol_sha256']==manifest['protocol_sha256']
    else:save(manifest_path,manifest)
    start=time.perf_counter();done=0;fail=0
    for case in cases:
        x=np.asarray(case['x']);y=np.asarray(case['y'])
        fits_path=R/'classicos'/f'{case["data_id"]}.json'
        if not fits_path.exists():
            models=[]
            for name in PARAMS:
                tick=time.perf_counter()
                try:
                    pars,predict,info=classic_fit(name,x,y,case['seed'])
                    record={'model':name,'parameters':pars,'failed':False,**info,**eval_record(predict,x,y,case['family'])}
                except Exception as exc:record={'model':name,'failed':True,'error':repr(exc)}
                record['duration_seconds']=time.perf_counter()-tick;models.append(record)
            save(fits_path,{'data_id':case['data_id'],'models':models})
        dest=R/case['id']/'resultado.json'
        if dest.exists():
            record=json.loads(dest.read_text(encoding='utf-8'));done+=1;fail+=int(record['failed']);continue
        print('START',case['id'],flush=True);tick=time.perf_counter()
        try:record={'failed':False,**search(case)}
        except Exception as exc:record={'failed':True,'error':repr(exc)}
        record.update(case=case['id'],data_id=case['data_id'],duration_seconds=time.perf_counter()-tick,
                      protocol_sha256=manifest['protocol_sha256'])
        save(dest,record);done+=1;fail+=int(record['failed'])
        state={'completed':done,'expected':84,'failures':fail,'last':case['id'],'elapsed_seconds':time.perf_counter()-start}
        save(R/'progresso.json',state);print('DONE',done,'/84',case['id'],'failed',record['failed'],flush=True)
    save(R/'execucao_concluida.json',{**state,'ended_utc':datetime.now(timezone.utc).isoformat()})

if __name__=='__main__':main()
