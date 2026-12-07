"""Recompute saved predictions, metrics, baselines and descriptive comparisons."""
from pathlib import Path
import ast,hashlib,json,operator,sys
import numpy as np
import pandas as pd
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import executar_benchmark as base

B=Path(__file__).resolve().parent;R=B/'resultados';OUT=B/'sintese';OUT.mkdir(exist_ok=True)
read=lambda p:json.loads(Path(p).read_text(encoding='utf-8'))
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.spines.top':False,'axes.spines.right':False})

def stats(v):
    a=np.array([x for x in v if x is not None and np.isfinite(x)],float)
    return {'n':len(a),'median':float(np.median(a)) if len(a) else None,
            'min':float(a.min()) if len(a) else None,'max':float(a.max()) if len(a) else None,
            'q1':float(np.quantile(a,.25)) if len(a) else None,'q3':float(np.quantile(a,.75)) if len(a) else None}

OPS={ast.Add:operator.add,ast.Sub:operator.sub,ast.Mult:operator.mul,ast.Div:operator.truediv,ast.Pow:operator.pow}
def arithmetic(source,x,name='x'):
    def visit(n):
        if isinstance(n,ast.Expression):return visit(n.body)
        if isinstance(n,ast.Constant) and isinstance(n.value,(int,float)):return n.value
        if isinstance(n,ast.Name) and n.id==name:return x
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,ast.USub):return -visit(n.operand)
        if isinstance(n,ast.BinOp) and type(n.op) in OPS:return OPS[type(n.op)](visit(n.left),visit(n.right))
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=='exp' and len(n.args)==1:return np.exp(visit(n.args[0]))
        raise ValueError(ast.dump(n))
    with np.errstate(all='ignore'):v=np.asarray(visit(ast.parse(source,mode='eval')),float)
    return np.full_like(x,float(v)) if v.ndim==0 else v

def verify_pred(p,q):
    p=np.asarray(p,float);q=np.asarray(q,float)
    assert p.shape==q.shape and np.array_equal(np.isfinite(p),np.isfinite(q))
    return float(np.max(np.abs(p[np.isfinite(p)]-q[np.isfinite(q)]))) if np.isfinite(p).any() else 0.

def exact_family(source,variable='x'):
    symbol=sp.Symbol(variable)
    expression=sp.sympify(source,locals={variable:symbol},rational=True)
    if not expression.is_rational_function(symbol):return {'family':'not_rational'}
    expression=sp.cancel(expression)
    num,den=map(lambda v:sp.Poly(v,symbol),sp.fraction(expression))
    result={'family':'other_rational','expression':str(expression)}
    if num.degree()==1 and num.nth(0)==0 and den.degree() in (1,2) and den.nth(1)!=0:
        pars={'mu_m':float(num.nth(1)/den.nth(1)),'Ks':float(den.nth(0)/den.nth(1))}
        if den.degree()==2:pars['Ki']=float(den.nth(1)/den.nth(2))
        if all(v>0 for v in pars.values()):result.update(family='Monod' if den.degree()==1 else 'Haldane',parameters=pars)
    return result

def baseline(x,y,z):
    order=np.argsort(x)
    return {'mean':np.full_like(z,float(np.mean(y))),'linear_flat':np.interp(z,x[order],y[order])}

def aicc(m,n):
    p=len(m['parameters']);k=p+1
    if m.get('failed') or n<=k+1:return float('inf')
    train=m['train_predictions'];error=np.array(train)-np.array(current_y)
    if not np.isfinite(error).all():return float('inf')
    sse=float(np.sum(error**2))
    return n*np.log(max(sse,1e-30)/n)+2*k+2*k*(k+1)/(n-k-1)

manifest=read(R/'manifesto_antes_das_buscas.json');complete=read(R/'execucao_concluida.json')
assert complete['completed']==complete['expected']==84
assert sha(B/'executar_benchmark.py')==manifest['script_sha256']
assert sha(B/'PROTOCOLO_PREVIO.md')==manifest['protocol_sha256']
G=np.array(manifest['test_grid'],float)
rows=[];records={};pred_diffs=[];metric_diffs=[];failures=[];fit_records={};unique_numeric_datasets=set();classification_corrections=[]
for c in manifest['cases']:
    case=c['id'];x=np.array(c['x']);y=np.array(c['y']);family=c['family'];current_y=y
    truth=base.fn(family,G,c['parameters']);den=float(truth.max())
    run=read(R/case/'resultado.json');records[case]=run
    unique_numeric_datasets.add(hashlib.sha256(np.column_stack([x,y]).astype('<f8').tobytes()).hexdigest())
    fits=read(R/'classicos'/f'{c["data_id"]}.json')['models']
    fit_records[c['data_id']]=fits
    valid=[m for m in fits if not m.get('failed')]
    for m in valid:
        p=base.fn(m['model'],G,m['parameters'])
        pred_diffs.append(verify_pred(p,m['test_predictions']))
        train_recomputed=base.fn(m['model'],x,m['parameters'])
        pred_diffs.append(verify_pred(train_recomputed,m['train_predictions']))
        inside=(G>=min(x))&(G<=max(x))
        checks=[('test_truth',truth,p),('train',y,train_recomputed),('test_internal',truth[inside],p[inside])]
        if (~inside).any():checks.append(('test_external',truth[~inside],p[~inside]))
        for field,target,pred in checks:
            metrics=base.metric(target,np.asarray(pred,float))
            for key in ('rmse','mae'):
                if metrics[key] is not None:metric_diffs.append(abs(metrics[key]-m[field][key]))
    oracle=next(m for m in fits if m['model']==family)
    best_aicc=min((aicc(m,len(x)) for m in valid),default=float('inf'))
    tied=[m for m in valid if np.isfinite(best_aicc) and abs(aicc(m,len(x))-best_aicc)<=1e-10]
    selected=min(tied,key=lambda m:(len(m['parameters']),list(base.PARAMS).index(m['model']))) if tied else None
    bases={k:base.metric(truth,p) for k,p in baseline(x,y,G).items()}
    row={k:c[k] for k in ['id','family','condition','seed','iterations','broad','noise_sigma']}
    row.update(n_train=len(x),failed=run['failed'],duration_seconds=run['duration_seconds'],
               oracle_rmse=None if oracle.get('failed') else oracle['test_truth']['rmse'],
               selected_classic=None if selected is None else selected['model'],
               selected_classic_rmse=None if selected is None else selected['test_truth']['rmse'],
               mean_rmse=bases['mean']['rmse'],linear_flat_rmse=bases['linear_flat']['rmse'],
               rmse=None,nrmse_percent=None,family_recovered=False,complexity_g=None,
               internal_nrmse_percent=None,external_nrmse_percent=None,
               selected_internal_nrmse_percent=None,selected_external_nrmse_percent=None)
    for field,key in [('test_internal','selected_internal_nrmse_percent'),('test_external','selected_external_nrmse_percent')]:
        if selected is not None and selected.get(field) is not None and selected[field]['rmse'] is not None:row[key]=100*selected[field]['rmse']/den
    if run['failed']:failures.append({'case':case,'error':run.get('error')})
    else:
        predicted=arithmetic(run['equation'],G)
        pred_diffs.append(verify_pred(predicted,run['test_predictions']))
        pred_diffs.append(verify_pred(arithmetic(run['equation'],x),run['train_predictions']))
        for field,target,pred in [('test_truth',truth,predicted),('train',y,arithmetic(run['equation'],x))]:
            metrics=base.metric(target,pred)
            for key in ['rmse','mae']:
                if metrics[key] is not None:metric_diffs.append(abs(metrics[key]-run[field][key]))
        structural=exact_family(run['equation']) if family in ['Monod','Haldane'] else {'family':'not_classified'}
        old_family=run['family_check'].get('family')
        canonical=lambda name:name if name in ['Monod','Haldane'] else 'other'
        if family in ['Monod','Haldane'] and canonical(structural['family'])!=canonical(old_family):
            classification_corrections.append({'case':case,'stored':run['family_check'],'exact_decimal':structural})
        row.update(rmse=run['test_truth']['rmse'],nrmse_percent=None if run['test_truth']['rmse'] is None else 100*run['test_truth']['rmse']/den,
                   family_recovered=structural['family']==family,complexity_g=run['complexity_g'],exact_family=structural['family'])
        inside=(G>=min(x))&(G<=max(x))
        for field,mask,key in [('test_internal',inside,'internal_nrmse_percent'),('test_external',~inside,'external_nrmse_percent')]:
            if not mask.any():continue
            metrics=base.metric(truth[mask],predicted[mask])
            for metric in ['rmse','mae']:
                if metrics[metric] is not None:metric_diffs.append(abs(metrics[metric]-run[field][metric]))
            row[key]=None if metrics['rmse'] is None else 100*metrics['rmse']/den
    for key in ['oracle_rmse','selected_classic_rmse','mean_rmse','linear_flat_rmse']:
        row[key.replace('_rmse','_nrmse_percent')]=None if row[key] is None else 100*row[key]/den
    rows.append(row)
assert len(rows)==84 and len(fit_records)==60
assert sum(len(v) for v in fit_records.values())==240
assert max(pred_diffs,default=0)<1e-6 and max(metric_diffs,default=0)<1e-12
df=pd.DataFrame(rows);df.to_csv(OUT/'buscas_conferidas.csv',index=False)
summary=[]
for family in base.PARAMS:
    for condition in base.CONDITIONS:
        block=df[(df.family==family)&(df.condition==condition)]
        summary.append({'family':family,'condition':condition,'expected':3,'execution_failures':int(block.failed.sum()),
            'prediction_failures':int((~block.failed & block.rmse.isna()).sum()),
            'pysr_nrmse_percent':stats(block.nrmse_percent),
            'oracle_nrmse_percent':stats(block.oracle_nrmse_percent),
            'selected_classic_nrmse_percent':stats(block.selected_classic_nrmse_percent),
            'linear_flat_nrmse_percent':stats(block.linear_flat_nrmse_percent),
            'mean_nrmse_percent':stats(block.mean_nrmse_percent),
            'internal_nrmse_percent':stats(block.internal_nrmse_percent),
            'external_nrmse_percent':stats(block.external_nrmse_percent),
            'selected_internal_nrmse_percent':stats(block.selected_internal_nrmse_percent),
            'selected_external_nrmse_percent':stats(block.selected_external_nrmse_percent),
            'family_recovered':int(block.family_recovered.sum()) if family in ('Monod','Haldane') else None,
            'complexity_g':stats(block.complexity_g),'duration_seconds':stats(block.duration_seconds),
            'pysr_lower_rmse_than_selected':int((block.rmse<block.selected_classic_rmse).sum()),
            'selected_classic_counts':block.selected_classic.value_counts().to_dict()})

# Previous experimental splits are re-read from retained JSON copies.
A=B/'antecedentes/acinetobacter';am=read(A/'manifesto_antes_das_buscas.json')
aci_cases=[c for c in am['cases'] if c['id'].startswith('acinetobacter_')]
models=['Monod','Haldane','Aiba','Yano','Edwards','Média','Interpolação','PySR']
aci={k:{'rmse':[],'residuals':[],'internal':[],'extreme':[]} for k in models};monod_diffs=[];haldane_peaks=[]
for c in aci_cases:
    S=np.array(c['S']);y=np.array(c['observed']);test=np.array(c['test'],bool)
    group='extreme' if test[0] or test[-1] else 'internal'
    fits=read(A/c['id']/'classicos.json')['models']
    for m in fits:
        p=np.array(m['predictions']);e=p[test]-y[test];r=float(np.sqrt(np.mean(e**2)))
        aci[m['model']]['rmse'].append(r);aci[m['model']]['residuals'].extend(e)
        aci[m['model']][group].append(r)
        if m['model']=='Monod':monod_diffs.append(float(np.max(np.abs(p-y[~test].mean()))))
        if m['model']=='Haldane':
            pars=m['parameters'];star=float(np.sqrt(pars['Ks']*pars['Ki']))
            haldane_peaks.append({'case':c['id'],'S_peak_mg_L':star,'within_training_range':bool(S[~test].min()<=star<=S[~test].max())})
    for key,p in baseline(S[~test],y[~test],S[test]).items():
        name='Média' if key=='mean' else 'Interpolação';e=p-y[test];r=float(np.sqrt(np.mean(e**2)))
        aci[name]['rmse'].append(r);aci[name]['residuals'].extend(e);aci[name][group].append(r)
    rseed=[]
    for seed in [42,43,44]:
        run=read(A/c['id']/f'pysr_semente_{seed}.json');assert not run['failed']
        p=np.array(run['predictions']);e=p[test]-y[test]
        rseed.append(float(np.sqrt(np.mean(e**2))));aci['PySR']['residuals'].extend(e)
    aci['PySR']['rmse'].append(float(np.median(rseed)));aci['PySR'][group].append(float(np.median(rseed)))
aci_summary={k:{'splits':stats(v['rmse']),'internal':stats(v['internal']),'extreme':stats(v['extreme']),
               'pooled_rmse':float(np.sqrt(np.mean(np.array(v['residuals'])**2)))} for k,v in aci.items()}
paired=np.array(aci['PySR']['rmse'])-np.array(aci['Haldane']['rmse'])
aci_comparison={'pysr_lower':int((paired < -1e-7).sum()),'haldane_lower':int((paired > 1e-7).sum()),
                'equivalent_tolerance':int((np.abs(paired)<=1e-7).sum()),'tolerance_h_1':1e-7,
                'Haldane_peak_distribution':stats([p['S_peak_mg_L'] for p in haldane_peaks]),
                'Haldane_peak_outside_train':sum(not p['within_training_range'] for p in haldane_peaks),
                'Haldane_peaks':haldane_peaks}

# Figures. Values summarize all three searches, never a best seed.
fig,axes=plt.subplots(2,1,figsize=(6.5,5.8),constrained_layout=True)
labels=['Referência','8 pontos','Ruído 2%','Sem baixos','Combinada','320 iterações','Racional']
for ax,field,title in zip(axes,['pysr_nrmse_percent','selected_classic_nrmse_percent'],['a) PySR guiado','b) Modelo clássico selecionado por AICc']):
    matrix=np.array([[next(s for s in summary if s['family']==f and s['condition']==c)[field]['median'] for c in base.CONDITIONS] for f in base.PARAMS],float)
    im=ax.imshow(np.maximum(matrix,1e-6),norm=LogNorm(vmin=1e-5,vmax=max(100,float(np.nanmax(matrix)))),cmap='Greys')
    ax.set_xticks(range(7),labels,rotation=25,ha='right');ax.set_yticks(range(4),list(base.PARAMS));ax.set_title(title,loc='left')
    for i in range(4):
        for j in range(7):
            v=matrix[i,j];s='falha' if not np.isfinite(v) else ('<0,001' if v<.001 else f'{v:.2f}'.replace('.',','))
            ax.text(j,i,s,ha='center',va='center',color='white' if np.isfinite(v) and v>5 else 'black',fontsize=8)
fig.savefig(OUT/'figura_benchmark.png',dpi=300);plt.close(fig)
fig,axes=plt.subplots(2,2,figsize=(6.5,5.3),constrained_layout=True)
for ax,family in zip(axes.flat,base.PARAMS):
    ax.plot(G,base.fn(family,G,base.PARAMS[family]),'k-',lw=1.8,label='Geradora')
    for seed,style in zip([42,43,44],['--',':','-.']):
        r=records[f'{family}_referencia_{seed}']
        if not r['failed']:ax.plot(G,r['test_predictions'],style,color='.45',lw=1,label=f'PySR {seed}')
    c=next(c for c in manifest['cases'] if c['id']==f'{family}_referencia_42')
    ax.scatter(c['x'],c['y'],s=9,c='black');ax.set_title(family,loc='left');ax.set_xlabel('Concentração normalizada x');ax.set_ylabel('Velocidade normalizada v')
handles,lab=axes[0,0].get_legend_handles_labels();fig.legend(handles,lab,loc='outside lower center',ncol=4,fontsize=8)
fig.savefig(OUT/'figura_controles_referencia.png',dpi=300,bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.4),constrained_layout=True)
order=['Média','Monod','Interpolação','Haldane','Yano','Edwards','Aiba','PySR']
ax.boxplot([aci[k]['rmse'] for k in order],tick_labels=order,showfliers=True,flierprops={'markersize':2},medianprops={'color':'black'})
ax.set_ylabel(r'RMSE reservado ($\mathrm{h}^{-1}$)');ax.tick_params(axis='x',rotation=25)
fig.savefig(OUT/'figura_acinetobacter_bases.png',dpi=300);plt.close(fig)

# Retrospective diagnostic, not a replacement selection or new search.
# The simplest noiseless family exposes the effect of a purely relative loss gate.
selection_audit=[];symbol=sp.Symbol('x0')
for seed in [42,43,44]:
    frame=pd.read_csv(R/f'Monod_referencia_{seed}'/'candidatas.csv')
    entries=[]
    for _,candidate in frame.iterrows():
        family=exact_family('x0*('+str(candidate['sympy_format'])+')','x0')['family']
        entries.append({'complexity_g':int(candidate.complexity),'loss':float(candidate.loss),
                        'score':float(candidate.score),'family':family,'admissible':bool(candidate.admissible),
                        'selected':bool(candidate.selected),'expression_g':str(candidate.sympy_format)})
    selection_audit.append({'seed':seed,'retained_monod':sum(e['family']=='Monod' for e in entries),
                            'selected_monod':sum(e['family']=='Monod' and e['selected'] for e in entries),
                            'candidates':entries})
base.save(OUT/'diagnostico_retrospectivo_selecao_monod.json',selection_audit)

if '--synthetic-only' in sys.argv:
    base.save(OUT/'resumo_sintetico.json',{'summary':summary,'numeric_datasets':len(unique_numeric_datasets),
              'max_prediction_difference':max(pred_diffs),'max_metric_difference':max(metric_diffs)})
    print(json.dumps(summary,ensure_ascii=False))
    print('NUMERIC_DATASETS',len(unique_numeric_datasets))
    sys.exit(0)

# New experimental case, evaluated only after all 18 searches.
O=B/'resultados_ocresol';om=read(O/'manifesto_antes_das_buscas.json');oc=read(O/'execucao_concluida.json')
assert oc['completed']==oc['expected']==18
for name,key in [('executar_ocresol.py','script_sha256'),('PROTOCOLO_OCRESOL.md','protocol_sha256'),('executar_benchmark.py','helper_sha256'),('fontes/ocresol_kaymaz2012.json','data_sha256'),('fontes/Kaymaz_2012_ocresol.pdf','pdf_sha256'),('extrair_ocresol.py','extraction_sha256')]:assert sha(B/name)==om[key]
S=np.array(om['S_mg_L']);y=np.array(om['mu_h_1']);x=S/100
ps={seed:[] for seed in [42,43,44]};cs={name:[] for name in base.PARAMS};bound={name:0 for name in base.PARAMS};ofail=[]
for i in range(6):
    fits=read(O/f'loo_{i+1:02}'/'classicos.json')['models']
    for m in fits:
        if m.get('failed'):cs[m['model']].append(None);continue
        p=np.array(m['predictions_mu_h_1']);cs[m['model']].append(float(p[i]));bound[m['model']]+=int(bool(m['boundary_indices']))
        pred_diffs.append(verify_pred(base.fn(m['model'],x,m['parameters_normalized']),p))
        metric_diffs.append(abs(base.metric(y[[i]],p[[i]])['rmse']-m['evaluation']['rmse']))
    for seed in ps:
        run=read(O/f'loo_{i+1:02}'/f'semente_{seed}'/'resultado.json')
        if run.get('failed'):ofail.append({'i':i,'seed':seed,'error':run.get('error')});ps[seed].append(None);continue
        p=arithmetic(run['equation_normalized_x'],x)
        pred_diffs.append(verify_pred(p,run['predictions_mu_h_1']))
        ps[seed].append(float(p[i]) if np.isfinite(p[i]) else None)
        if run['evaluation']['rmse'] is not None:metric_diffs.append(abs(abs(p[i]-y[i])-run['evaluation']['rmse']))
ocresol={'source':read(B/'fontes/ocresol_kaymaz2012.json'),'models':{},'pysr_seeds':{},'execution_failures':ofail}
for name,p in cs.items():ocresol['models'][name]={'predictions':p,'metrics':base.metric(y,np.array(p,float)),'boundary_folds':bound[name]}
for seed,p in ps.items():ocresol['pysr_seeds'][str(seed)]={'predictions':p,'metrics':base.metric(y,np.array(p,float))}
seed_errors=[v['metrics']['rmse'] for v in ocresol['pysr_seeds'].values()]
ocresol['pysr_rmse_across_seeds']=stats(seed_errors)
matrix=np.array(list(ps.values()),float)
median_pred=np.median(matrix,axis=0)
ocresol['median_predictions']=median_pred;ocresol['metrics_of_median_predictions']=base.metric(y,median_pred)
for name in ['mean','linear_flat']:
    p=[baseline(x[np.arange(6)!=i],y[np.arange(6)!=i],x[[i]])[name][0] for i in range(6)]
    ocresol['models'][name]={'predictions':p,'metrics':base.metric(y,np.array(p))}
pub=lambda z:.519*z/(223.84+z+z*z/130.883)
ocresol['published_Haldane_diagnostic']={'metrics_all_markers':base.metric(y,pub(S)),
    'peak_S_mg_L':float(np.sqrt(223.84*130.883)),'peak_mu_h_1':float(.519/(1+2*np.sqrt(223.84/130.883))),
    'not_a_matched_training_comparison':True}
fig,axes=plt.subplots(2,1,figsize=(6.5,5.5),constrained_layout=True)
z=np.linspace(0,550,1000);axes[0].plot(z,pub(z),'k--',label='Haldane publicado (diagnóstico)')
axes[0].scatter(S,y,c='black',label='Marcadores digitalizados',zorder=5)
axes[0].scatter(S,median_pred,facecolors='none',edgecolors='.3',marker='s',label='PySR: previsão mediana fora do ajuste')
axes[0].scatter(S,cs['Haldane'],c='black',marker='x',label='Haldane reajustado: fora do ajuste')
axes[0].set_xlabel('Concentração inicial de o-cresol (mg/L)');axes[0].set_ylabel(r'$\mu$ ($\mathrm{h}^{-1}$)');axes[0].legend(fontsize=7)
for seed,mark,shade in zip(ps,['o','s','^'],['.15','.45','.7']):axes[1].scatter(S,np.array(ps[seed],float)-y,marker=mark,color=shade,label=f'PySR {seed}')
axes[1].axhline(0,color='black',ls='--',lw=.8);axes[1].set_xlabel('Concentração inicial de o-cresol (mg/L)');axes[1].set_ylabel(r'Previsão − marcador ($\mathrm{h}^{-1}$)');axes[1].legend(fontsize=8)
fig.savefig(OUT/'figura_ocresol.png',dpi=300);plt.close(fig)

audit={'synthetic_searches':84,'synthetic_classical_fits':240,'synthetic_data_records':len(fit_records),
       'synthetic_numerically_distinct_datasets':len(unique_numeric_datasets),'ocresol_searches':18,'ocresol_classical_fits':24,
       'new_searches_total':102,'new_classical_fits_total':264,'execution_failures_synthetic':len(failures),
       'execution_failures_ocresol':len(ofail),'max_prediction_difference':max(pred_diffs,default=0),
       'max_metric_difference':max(metric_diffs,default=0),'pre_registered_hashes_verified':True,
       'exact_decimal_family_classification_corrections':len(classification_corrections)}
assert audit['max_prediction_difference']<1e-6 and audit['max_metric_difference']<1e-12
report={'execution':complete,'verification':audit,'synthetic_summary':summary,'synthetic_runs':rows,
        'acinetobacter':aci_summary,'acinetobacter_comparison':aci_comparison,'monod_max_difference_from_mean':max(monod_diffs),
        'ocresol':ocresol,'retrospective_monod_selection':selection_audit,'classification_corrections':classification_corrections,
        'source_hashes':{'AICc_addendum':sha(B/'ADENDO_SELECAO_CLASSICA.md'),'implementation_note':sha(B/'NOTA_DE_IMPLEMENTACAO.md')}}
save=base.save;save(OUT/'resumo_v006.json',report);save(OUT/'verificacao_numerica.json',audit)
print(json.dumps(audit,indent=2));print('CONSOLIDATION COMPLETE')
