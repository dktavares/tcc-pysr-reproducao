import argparse
from pathlib import Path
from datetime import datetime, timezone
import csv
import hashlib
import importlib.metadata
import json
import sys
import time
import numpy as np
from scipy.optimize import least_squares

sys.stdout.reconfigure(encoding='utf-8')
B=Path(__file__).resolve().parent
F=B/'fontes'
parser = argparse.ArgumentParser(
    description="Reajusta as duas formas de Luong e confere o PySR arquivado para Aisami et al. (2019)."
)
parser.add_argument("--saida", type=Path, required=True, help="Pasta nova ou vazia para gravar a comparação.")
O = parser.parse_args().saida.resolve()
if O.exists() and (not O.is_dir() or any(O.iterdir())):
    parser.error("--saida deve apontar para uma pasta nova ou vazia")
O.mkdir(parents=True, exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
paths={n:F/n for n in ['dados_aisami.json','pysr_aisami.json','luong_variante_anterior.json']}
hashes={n:sha(p) for n,p in paths.items()}
data=json.loads(paths['dados_aisami.json'].read_text(encoding='utf-8'))['pontos']
archive=json.loads(paths['pysr_aisami.json'].read_text(encoding='utf-8'))
previous=json.loads(paths['luong_variante_anterior.json'].read_text(encoding='utf-8'))
S=np.array([r['S_mg_L'] for r in data],float)
y=np.array([r['mu_h_1'] for r in data],float)
tr=np.array([r['uso']=='treino' for r in data]);te=~tr
assert S[tr].tolist()==[100,200,800,1100,1700]
assert S[te].tolist()==[500,1400]
lo=np.array([1e-8,1e-6,1700.0001,.05]);hi=np.array([7.77,170000,17000,10.])
rng=np.random.default_rng(42)
starts=[np.array([.15,50.,2200.,1.])]
starts += [np.exp(rng.uniform(np.log(lo*1.01),np.log(hi*.99))) for _ in range(12)]

def curve(s,p,literal):
    mu,ks,sm,n=p
    s=np.asarray(s,float)
    if literal: return mu*s/(ks+s)*(1-(s/sm)**n)
    return mu*s/(ks+s)*np.maximum(1-s/sm,0.)**n

def metrics(pred,mask):
    residual=pred[mask]-y[mask]
    return {'n':int(mask.sum()),'sse':float(residual@residual),'rmse_h_1':float(np.sqrt(np.mean(residual**2))),
            'mae_h_1':float(np.mean(abs(residual)))}

rows=[]
details=[]
start_time=time.monotonic()
for literal,name in [(False,'Luong_variante_anterior_reproduzida'),(True,'Luong_literal_reajustado')]:
    solutions=[]
    for index,x0 in enumerate(starts):
        fit=least_squares(lambda p:(curve(S[tr],p,literal)-y[tr])/max(y[tr]),x0,
                          bounds=(lo,hi),x_scale='jac',max_nfev=30000)
        sse=float(np.sum((curve(S[tr],fit.x,literal)-y[tr])**2))
        solutions.append((fit,sse))
        details.append({'model':name,'start_index':index,'initial_parameters':x0.tolist(),'parameters':fit.x.tolist(),
                        'success':bool(fit.success),'status':int(fit.status),'message':str(fit.message),
                        'nfev':int(fit.nfev),'sse_train':sse})
    eligible=[(fit,sse) for fit,sse in solutions if fit.success and np.isfinite(sse)]
    assert eligible
    fit,sse=min(eligible,key=lambda pair:pair[1])
    p=fit.x;pred=curve(S,p,literal)
    assert np.all(np.isfinite(pred)) and np.all(pred>=0)
    # Relative parameter perturbations, with residuals normalized by max training mu.
    scaled_jac=fit.jac*p[np.newaxis,:]
    singular=np.linalg.svd(scaled_jac,compute_uv=False)
    raw_2000=float(curve(np.array([2000.]),p,literal)[0])
    inside=bool(2000<=p[2])
    row={'model':name,'parameters':dict(zip(['mu_m_h_1','Ks_mg_L','Sm_mg_L','n'],p.tolist())),
         'train':metrics(pred,tr),'evaluation':metrics(pred,te),'all':metrics(pred,np.ones(len(S),bool)),
         'predictions_h_1':pred.tolist(),'active_mask':fit.active_mask.tolist(),
         'scaled_jacobian_singular_values':singular.tolist(),
         'scaled_jacobian_condition_number':float(singular[0]/singular[-1]),
         'diagnostic_2000':{'within_model_domain':inside,'mu_h_1':raw_2000 if inside else None,
                            'raw_formula_value_h_1':raw_2000,'used_for_selection':False},
         'successful_starts':sum(bool(f.success) for f,_ in solutions), 'total_starts':len(starts)}
    rows.append(row)

assert abs(rows[0]['evaluation']['rmse_h_1']-previous['rmse_evaluation'])<1e-7
pub=np.array([.099,17.34,2053.,.801])
pred=curve(S,pub,True)
rows.append({'model':'Luong_literal_parametros_publicados','parameters':dict(zip(['mu_m_h_1','Ks_mg_L','Sm_mg_L','n'],pub.tolist())),
             'train':metrics(pred,tr),'evaluation':metrics(pred,te),'all':metrics(pred,np.ones(len(S),bool)),
             'predictions_h_1':pred.tolist(),'new_fit':False,'comparable_training_protocol_established':False})
for run in sorted(archive['pysr'],key=lambda r:r['seed']):
    pred=np.array(run['predictions'],float)
    assert abs(metrics(pred,te)['rmse_h_1']-run['rmse_evaluation'])<1e-12
    rows.append({'model':'PySR_semente_'+str(run['seed']),'equation':run['equation'],'new_fit':False,
                 'train':metrics(pred,tr),'evaluation':metrics(pred,te),'all':metrics(pred,np.ones(len(S),bool)),
                 'predictions_h_1':pred.tolist()})

flat=[];points=[]
for row in rows:
    flat.append({'model':row['model'],'RMSE_train_h_1':row['train']['rmse_h_1'],
                 'RMSE_evaluation_h_1':row['evaluation']['rmse_h_1'],'MAE_evaluation_h_1':row['evaluation']['mae_h_1']})
    for i,source in enumerate(data):
        points.append({'model':row['model'],'S0_mg_L':float(S[i]),'mu_observed_h_1':float(y[i]),
                       'mu_predicted_h_1':row['predictions_h_1'][i],'use':source['uso']})
for filename,records in [('metricas_comparacao.csv',flat),('previsoes_comparacao.csv',points)]:
    with (O/filename).open('w',newline='',encoding='utf-8-sig') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
report={'started_utc':datetime.now(timezone.utc).isoformat(),'new_pysr_training':False,'new_literal_fit':True,
        'same_train_and_evaluation_as_archived_pysr':True,'selection':'lowest converged finite training SSE, no evaluation-based selection',
        'parameter_bounds':{'lower':lo.tolist(),'upper':hi.tolist()},'starts':len(starts),'seed':42,
        'S_train_mg_L':S[tr].tolist(),'S_evaluation_mg_L':S[te].tolist(),
        'versions':{p:importlib.metadata.version(p) for p in ['numpy','scipy']},
        'literal_formula':'mu_m*S/(Ks+S)*(1-(S/Sm)**n)','previous_variant':'mu_m*S/(Ks+S)*(1-S/Sm)**n',
        'source_hashes':hashes,'elapsed_seconds':time.monotonic()-start_time,'models':rows,
        'limitations':['five training points for four classical parameters','retrospective internal evaluation, not external validation',
                       'figure-derived values, original measurement uncertainty unavailable','published parameters are a separate descriptive reference',
                       'seed spread is not a confidence interval','no qualitative no-growth record was turned into a numeric zero']}
assert all(sha(paths[n])==value for n,value in hashes.items())
(O/'resumo_ajuste_literal.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
(O/'todas_inicializacoes.json').write_text(json.dumps(details,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'metrics':flat,'literal':rows[1]['parameters'],'literal_domain_diagnostic':rows[1]['diagnostic_2000'],
                  'condition_number':rows[1]['scaled_jacobian_condition_number']},ensure_ascii=True,indent=2))
