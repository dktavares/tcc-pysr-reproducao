from pathlib import Path
import importlib.util, importlib.metadata, sys, json, time, hashlib, platform
from datetime import datetime, timezone
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__file__).resolve().parent
SRC=ROOT/'codigo_base/validar_modelos.py'
if (ROOT/'resultados/resumo_novo_teste_aisami.json').exists():
    raise SystemExit('Resultados preservados. Para repetir, copie o conjunto de scripts, dados e codigo_base para outra pasta e utilize uma pasta resultados vazia.')
if hashlib.sha256(SRC.read_bytes()).hexdigest()!='8a9b6fb1af10e12bfac241040e49aca4293663ff38e49024a8163ff9d4275af2':
    raise SystemExit('A rotina-base difere da versao utilizada no teste arquivado.')
spec=importlib.util.spec_from_file_location('metodos_tcc_existentes',SRC)
m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
OUT=ROOT/'resultados';OUT.mkdir(exist_ok=True)
m.PASTA_RESULTADOS=OUT
data=json.loads((ROOT/'aisami_2019_digitalizacao.json').read_text(encoding='utf-8'))
S=np.array([r['S_mg_L'] for r in data['pontos']],float)
y=np.array([r['mu_h_1'] for r in data['pontos']],float)
train=np.array([r['uso']=='treino' for r in data['pontos']]);test=~train
report={'source':data['fonte'],'new_test':True,'started_utc':datetime.now(timezone.utc).isoformat(),'python':sys.version,'platform':platform.platform(),'versions':{p:importlib.metadata.version(p) for p in ['pysr','numpy','pandas','scipy','sympy']},'source_code_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),'data_sha256':hashlib.sha256((ROOT/'aisami_2019_digitalizacao.json').read_bytes()).hexdigest(),'n_train':int(train.sum()),'n_evaluation':int(test.sum()),'S_train_mg_L':S[train].tolist(),'S_evaluation_mg_L':S[test].tolist(),'configuration':{'seeds':[42,43,44],'iterations':80,'mode':'guiado','maxsize':20,'populations':25,'unary':['square'],'binary':['+','-','*','/'],'selection_and_filters':'unchanged project implementation'},'classical':[],'pysr':[]}
def save():
    (OUT/'resumo_novo_teste_aisami.json').write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def evaluate(f):
    yp=np.asarray(f(S),float)
    a=m.metricas(y[train],yp[train]);b=m.metricas(y[test],yp[test])
    return {'rmse_train':a['rmse'],'rmse_evaluation':b['rmse'],'mae_evaluation':b['mae'],'predictions':yp.tolist(),'mu_at_2000_diagnostic_not_scored':float(f(np.array([2000.]))[0]),'curve_warning':m.alerta_curva_pysr(f,float(max(S[train])),float(max(y[train])))}
for model in m.MODELOS:
    t=time.monotonic()
    pars,_=m.ajustar_modelo(model,S[train],y[train],seed=42,n_chutes_aleatorios=12)
    f=lambda v,model=model,pars=pars:model.funcao(np.asarray(v,float),*pars)
    row={'model':model.nome,'seconds':time.monotonic()-t,'parameters':m.parametros_publicaveis(model,pars),'parameter_warning':m.parametros_no_limite(model,pars,S[train],y[train]),**evaluate(f)}
    report['classical'].append(row);save();print('CLASSICAL',model.nome,row['rmse_evaluation'],flush=True)
for seed in [42,43,44]:
    print('START_PYSR',seed,datetime.now(timezone.utc).isoformat(),flush=True);t=time.monotonic()
    try:
        eq,f,pareto,name=m.executar_pysr(f'aisami_2019_seed_{seed}',S[train],y[train],80,'guiado',seed)
        # JSON report is the canonical numerical record; preserve candidate table as trace.
        pareto.to_csv(OUT/f'pareto_aisami_seed_{seed}.csv',index=False)
        row={'seed':seed,'status':'ok','equation':eq,'seconds':time.monotonic()-t,**evaluate(f)}
    except Exception as e:
        row={'seed':seed,'status':'failed','seconds':time.monotonic()-t,'error':type(e).__name__+': '+str(e)}
    report['pysr'].append(row);save();print('END_PYSR',json.dumps(row,ensure_ascii=False),flush=True)
report['finished_utc']=datetime.now(timezone.utc).isoformat();save()
print('FINISHED',OUT/'resumo_novo_teste_aisami.json',flush=True)
