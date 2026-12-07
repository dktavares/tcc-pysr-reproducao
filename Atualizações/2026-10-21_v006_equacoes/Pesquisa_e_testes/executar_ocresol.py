from pathlib import Path
import os
os.environ.setdefault('JULIA_PKG_OFFLINE','true')
os.environ.setdefault('JULIA_NUM_THREADS','1')
import json,time,hashlib,importlib.metadata
from datetime import datetime,timezone
import numpy as np
import executar_benchmark as base

B=Path(__file__).resolve().parent;R=B/'resultados_ocresol'
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
save=base.save
source=json.loads((B/'fontes/ocresol_kaymaz2012.json').read_text(encoding='utf-8'))
S=np.array([p['S0_mg_L'] for p in source['points']]);y=np.array([p['mu_h_1'] for p in source['points']]);X=S/100.

def search(xtrain,ytrain,xall,seed,folder):
    from pysr import PySRRegressor
    model=PySRRegressor(niterations=80,populations=12,maxsize=25,precision=64,
        parallelism='serial',deterministic=True,random_state=seed,progress=False,verbosity=0,
        model_selection='best',binary_operators=['+','-','*','/','^'],unary_operators=['square','exp'],
        constraints={'^':(10,1),'exp':10},output_directory=str(folder/'pysr_runs'))
    model.fit(xtrain[:,None],ytrain/xtrain,weights=(xtrain/max(xtrain))**2)
    frame=model.equations_.copy();admissible=[]
    for _,row in frame.iterrows():
        f=row['lambda_format']
        def predict(z):
            z=np.asarray(z,float).reshape(-1)
            with np.errstate(all='ignore'):
                g=np.asarray(f(z[:,None]),float).reshape(-1)
                if len(g)==1:g=np.full_like(z,float(g[0]))
                return z*g
        try:
            d=base.diagnostics(predict,xtrain,ytrain)
            ok=all(d[k] for k in ['finite','nonnegative','amplitude_ok'])
        except Exception:ok=False
        admissible.append(ok)
    frame['admissible']=admissible;good=frame[frame.admissible]
    if good.empty:raise RuntimeError('No admissible retained expression')
    eligible=good[good.loss<=1.5*float(good.loss.min())]
    selected=eligible.score.astype(float).idxmax();row=frame.loc[selected]
    frame['selected']=frame.index==selected
    frame.drop(columns=['lambda_format'],errors='ignore').to_csv(folder/'candidatas.csv',index=False)
    f=row['lambda_format']
    def predict(z):
        z=np.asarray(z,float).reshape(-1)
        with np.errstate(all='ignore'):
            g=np.asarray(f(z[:,None]),float).reshape(-1)
            if len(g)==1:g=np.full_like(z,float(g[0]))
            return z*g
    p=predict(xall)
    return {'equation_normalized_x':'x*('+str(row['sympy_format']).replace('x0','x')+')',
            'S_scale_mg_L':100,'complexity_g':int(row.complexity),'loss':float(row.loss),
            'score':float(row.score),'predictions_mu_h_1':p,
            'all_predictions_finite':bool(np.isfinite(p).all()),
            'diagnostic':base.diagnostics(predict,xtrain,ytrain)}

def main():
    manifest={'started_utc':datetime.now(timezone.utc).isoformat(),'protocol_sha256':sha(B/'PROTOCOLO_OCRESOL.md'),
              'script_sha256':sha(__file__),'helper_sha256':sha(B/'executar_benchmark.py'),
              'data_sha256':sha(B/'fontes/ocresol_kaymaz2012.json'),
              'pdf_sha256':sha(B/'fontes/Kaymaz_2012_ocresol.pdf'),
              'extraction_sha256':sha(B/'extrair_ocresol.py'),'S_mg_L':S,'mu_h_1':y,
              'expected_searches':18,'expected_classical_fits':24,
              'pysr_version':importlib.metadata.version('pysr')}
    dest=R/'manifesto_antes_das_buscas.json'
    if dest.exists():
        previous=json.loads(dest.read_text(encoding='utf-8'))
        for key in ['protocol_sha256','script_sha256','helper_sha256','data_sha256','pdf_sha256','extraction_sha256']:assert previous[key]==manifest[key]
    else:save(dest,manifest)
    start=time.perf_counter();completed=0;failures=0
    for i in range(6):
        folder=R/f'loo_{i+1:02}';folder.mkdir(parents=True,exist_ok=True)
        train=np.arange(6)!=i
        classic_path=folder/'classicos.json'
        if not classic_path.exists():
            models=[]
            for name in base.PARAMS:
                tick=time.perf_counter()
                try:
                    pars,predict,info=base.classic_fit(name,X[train],y[train],42)
                    p=predict(X)
                    record={'model':name,'parameters_normalized':pars,'predictions_mu_h_1':p,
                            'evaluation':base.metric(y[~train],p[~train]),'train':base.metric(y[train],p[train]),
                            'diagnostic':base.diagnostics(predict,X[train],y[train]),'failed':False,**info}
                except Exception as exc:record={'model':name,'failed':True,'error':repr(exc)}
                record['duration_seconds']=time.perf_counter()-tick;models.append(record)
            save(classic_path,{'held_index':i,'models':models})
        for seed in [42,43,44]:
            folder_seed=folder/f'semente_{seed}';folder_seed.mkdir(exist_ok=True)
            dest=folder_seed/'resultado.json'
            if dest.exists():completed+=1;continue
            print('START_OCRESOL',i+1,seed,flush=True);tick=time.perf_counter()
            try:
                record={'failed':False,**search(X[train],y[train],X,seed,folder_seed)}
                p=np.array(record['predictions_mu_h_1'])
                record.update(evaluation=base.metric(y[~train],p[~train]),train=base.metric(y[train],p[train]))
            except Exception as exc:record={'failed':True,'error':repr(exc)}
            record.update(held_index=i,seed=seed,held_S_mg_L=float(S[i]),
                          extrapolation=bool(X[i]<min(X[train]) or X[i]>max(X[train])),
                          duration_seconds=time.perf_counter()-tick,protocol_sha256=manifest['protocol_sha256'])
            save(dest,record);completed+=1;failures+=int(record['failed'])
            save(R/'progresso.json',{'completed':completed,'expected':18,'failures':failures,'elapsed_seconds':time.perf_counter()-start})
            print('DONE_OCRESOL',completed,'/18',record['failed'],flush=True)
    save(R/'execucao_concluida.json',{'completed':completed,'expected':18,'failures':failures,
         'elapsed_seconds':time.perf_counter()-start,'ended_utc':datetime.now(timezone.utc).isoformat()})

if __name__=='__main__':main()
