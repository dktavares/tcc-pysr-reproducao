"""Recompute saved predictions without Julia and produce final grouped-CV summaries."""
from pathlib import Path
import json,hashlib,csv
import numpy as np
import sympy as sp

B=Path(__file__).resolve().parent;R=B/'resultados';S=B/'sintese'
SHA=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()

def fmt(value):
    if value is None:return 'Indisponível'
    return f'{value:.3e}' if abs(value)>=1e5 else f'{value:.5f}'

def metric(y,p):
    y=np.asarray(y,float);p=np.asarray(p,float)
    if not np.isfinite(p).all():return dict(rmse=None,mae=None,nonfinite=True)
    return dict(rmse=float(np.sqrt(np.mean((p-y)**2))),mae=float(np.mean(np.abs(p-y))),nonfinite=False)

def formula(name,x,p):
    a,k=p[:2]
    if name=='Monod':return a*x/(k+x)
    if name=='Haldane':return a*x/(k+x+x*x/p[2])
    if name=='Aiba':return a*x*np.exp(-x/p[2])/(k+x)
    if name=='Luong':return a*x*np.maximum(1-x/p[2],0)**p[3]/(k+x)
    raise ValueError(name)

def main():
    data=json.loads((B/'dados_conferidos.json').read_text(encoding='utf-8'))
    manifest=json.loads((R/'manifesto_antes_dos_ajustes.json').read_text(encoding='utf-8'))
    for key,path in [('protocol_sha256',B.parent/'PROTOCOLO_NOVO_TESTE.md'),('script_sha256',B/'executar_novo_teste.py'),
      ('extraction_sha256',B/'extrair_fonte.py'),('data_sha256',B/'dados_conferidos.json'),('workbook_sha256',B/'fonte_original.xlsx')]:
        assert manifest[key]==SHA(path),f'Changed frozen input: {path}'
    assert (R/'execucao_concluida.json').exists(),'Execution incomplete; no final synthesis'
    max_prediction_diff=0.;max_metric_diff=0.;counts=dict(classic=0,pysr=0,classic_failed=0,pysr_failed=0,pysr_prediction_failures=0,pysr_negative_reserved_predictions=0)
    summary={};detail=[];extrapolation_diagnostics=[]
    for strain in ['EM42','EM42_deltaDelta']:
        pts=[p for p in data['points'] if p['strain']==strain]
        x=np.array([p['S0_g_L'] for p in pts]);y=np.array([p['mu_mean_h_1'] for p in pts])
        pred_by={k:[] for k in ['Monod','Haldane','Aiba','Luong','Média','Interpolação']}
        boundaries={k:0 for k in ['Monod','Haldane','Aiba','Luong']}
        durations={k:[] for k in ['Monod','Haldane','Aiba','Luong','PySR']}
        by_seed={str(seed):[] for seed in [42,43,44]}
        failed_models=set();failed_seeds=set()
        for held in range(6):
            folder=R/strain/f'loo_{held+1:02}';c=json.loads((folder/'classicos.json').read_text(encoding='utf-8'))
            assert c['held_S0_g_L']==float(x[held]) and abs(c['held_mu_h_1']-y[held])<1e-15
            for a in c['models']:
                counts['classic']+=1;durations[a['model']].append(a['duration_seconds'])
                if a['failed']:
                    counts['classic_failed']+=1;failed_models.add(a['model']);pred_by[a['model']].append(None);continue
                pred=formula(a['model'],x,np.array(a['parameters']))
                diff=float(np.max(np.abs(pred-np.array(a['predictions_mu_h_1']))));max_prediction_diff=max(max_prediction_diff,diff)
                expected=metric(y[[held]],pred[[held]])
                for k in ['rmse','mae']:max_metric_diff=max(max_metric_diff,abs(expected[k]-a['evaluation'][k]))
                pred_by[a['model']].append(float(pred[held]));boundaries[a['model']]+=bool(a['boundary_indices'])
                detail.append(dict(strain=strain,held_S0_g_L=float(x[held]),method=a['model'],seed='',
                  observed_mu_h_1=float(y[held]),predicted_mu_h_1=float(pred[held]),duration_seconds=a['duration_seconds'],
                  boundary=bool(a['boundary_indices']),failed=False))
            for name,key in [('Média','mean_predictions_mu_h_1'),('Interpolação','linear_flat_predictions_mu_h_1')]:
                pred_by[name].append(c['references'][key][held])
            for seed in [42,43,44]:
                a=json.loads((folder/f'semente_{seed}'/'resultado.json').read_text(encoding='utf-8'));counts['pysr']+=1
                durations['PySR'].append(a['duration_seconds'])
                if a['failed']:
                    counts['pysr_failed']+=1;failed_seeds.add(str(seed));by_seed[str(seed)].append(None);continue
                assert a['protocol_sha256']==manifest['protocol_sha256']
                var=sp.Symbol('x');expr=sp.sympify(a['equation_normalized_x'],locals={'x':var})
                with np.errstate(all='ignore'):pred=np.asarray(sp.lambdify(var,expr,'numpy')(x),float)
                if pred.shape==():pred=np.full_like(x,float(pred))
                if np.isfinite(pred).all():
                    max_prediction_diff=max(max_prediction_diff,float(np.max(np.abs(pred-np.array(a['predictions_mu_h_1'])))))
                    expected=metric(y[[held]],pred[[held]])
                    for k in ['rmse','mae']:max_metric_diff=max(max_metric_diff,abs(expected[k]-a['evaluation'][k]))
                else:
                    failed_seeds.add(str(seed));counts['pysr_prediction_failures']+=1
                by_seed[str(seed)].append(float(pred[held]) if np.isfinite(pred[held]) else None)
                counts['pysr_negative_reserved_predictions']+=int(np.isfinite(pred[held]) and pred[held]<-1e-8)
                if held in [0,5]:
                    extrapolation_diagnostics.append(dict(strain=strain,seed=seed,S0_g_L=float(x[held]),
                      observed_mu_h_1=float(y[held]),predicted_mu_h_1=float(pred[held]) if np.isfinite(pred[held]) else None,
                      training_range=[float(x[np.arange(6)!=held].min()),float(x[np.arange(6)!=held].max())],
                      filter_domain=a['diagnostic']['domain'],filter_cap_h_1=a['diagnostic']['cap'],
                      held_prediction_above_training_cap=bool(pred[held]>a['diagnostic']['cap']),
                      held_prediction_magnitude_above_training_cap=bool(abs(pred[held])>a['diagnostic']['cap']),
                      held_prediction_negative=bool(pred[held]<-1e-8),equation_normalized_x=a['equation_normalized_x']))
                detail.append(dict(strain=strain,held_S0_g_L=float(x[held]),method='PySR',seed=seed,
                  observed_mu_h_1=float(y[held]),predicted_mu_h_1=float(pred[held]) if np.isfinite(pred[held]) else None,
                  duration_seconds=a['duration_seconds'],boundary='',failed=not np.isfinite(pred[held])))
        models={}
        for name,p in pred_by.items():
            models[name]=dict(predictions=p,complete=name not in failed_models,
              metrics=metric(y,p) if name not in failed_models else None,boundary_folds=boundaries.get(name),
              internal_metrics=metric(y[1:5],p[1:5]) if name not in failed_models else None,
              extreme_metrics=metric(y[[0,5]],np.array(p)[[0,5]]) if name not in failed_models else None,
              total_duration_seconds=sum(durations.get(name,[])))
        seeds={key:dict(predictions=p,complete=key not in failed_seeds,
          metrics=metric(y,p) if key not in failed_seeds else None,
          internal_metrics=metric(y[1:5],p[1:5]) if key not in failed_seeds else None,
          extreme_metrics=metric(y[[0,5]],np.array(p)[[0,5]]) if key not in failed_seeds else None) for key,p in by_seed.items()}
        complete=not failed_seeds
        rmses=[v['metrics']['rmse'] for v in seeds.values()] if complete else []
        maes=[v['metrics']['mae'] for v in seeds.values()] if complete else []
        summary[strain]=dict(S0_g_L=x.tolist(),mu_mean_h_1=y.tolist(),mu_sd_h_1=[p['mu_sd_h_1'] for p in pts],
          n_replicates_per_S=4,models=models,pysr_seeds=seeds,
          pysr_summary=dict(complete=complete,rmse_median=float(np.median(rmses)) if complete else None,
            rmse_min=min(rmses) if complete else None,rmse_max=max(rmses) if complete else None,
            mae_median=float(np.median(maes)) if complete else None,
            internal_rmse_median=float(np.median([v['internal_metrics']['rmse'] for v in seeds.values()])) if complete else None,
            internal_mae_median=float(np.median([v['internal_metrics']['mae'] for v in seeds.values()])) if complete else None,
            extreme_rmse_median=float(np.median([v['extreme_metrics']['rmse'] for v in seeds.values()])) if complete else None,
            extreme_mae_median=float(np.median([v['extreme_metrics']['mae'] for v in seeds.values()])) if complete else None,
            total_duration_seconds=sum(durations['PySR'])))
    assert counts['classic']==48 and counts['pysr']==36,counts
    assert max_prediction_diff<1e-9 and max_metric_diff<1e-9,(max_prediction_diff,max_metric_diff)
    S.mkdir(exist_ok=True)
    output=dict(source_sha256=data['source_sha256'],manifest=manifest,verification=dict(**counts,
      max_prediction_difference=max_prediction_diff,max_metric_difference=max_metric_diff,
      frozen_hashes_verified=True),strains=summary,reserved_extrapolation_diagnostics=extrapolation_diagnostics)
    (S/'resumo_novo_teste.json').write_text(json.dumps(output,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    with (S/'previsoes_reservadas.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(detail[0]));w.writeheader();w.writerows(detail)
    lines=['# Comparação com dados de glicose','',
      'Fonte: Popelářová et al. (2026), DOI 10.1111/1751-7915.70406; planilha original, aba Supp. Fig. S2.',
      'São seis concentrações e quatro réplicas por concentração em cada linhagem. O alvo é a média das taxas de crescimento tabuladas pelos autores. Cada divisão retira uma concentração inteira, com todas as suas réplicas; ajusta-se às cinco restantes. Não se seleciona por erro reservado.',
      'O RMSE e o MAE agregam seis previsões reservadas por procedimento. Para o PySR, apresentam-se a mediana dos três erros agregados por semente e sua faixa, sem escolher a melhor semente. Todos os erros estão em h⁻¹.','']
    for strain,a in summary.items():
        lines+=['## '+strain.replace('_deltaDelta',' Δgcd ΔhexR'),'','| Procedimento | RMSE em h⁻¹ | MAE em h⁻¹ | Divisões com limite atingido |','|---|---:|---:|---:|']
        for name in ['Monod','Haldane','Aiba','Luong','Interpolação','Média']:
            m=a['models'][name];e=m['metrics']
            lines.append(f"| {name} | {fmt(e['rmse'])} | {fmt(e['mae'])} | {m['boundary_folds'] if m['boundary_folds'] is not None else 'Não se aplica'} |" if e else f'| {name} | Incompleto | Incompleto | Ver registro |')
        g=a['pysr_summary']
        if g['complete']:
            lines.append(f"| PySR, mediana das três sementes | {fmt(g['rmse_median'])} | {fmt(g['mae_median'])} | Não se aplica |")
            lines+=['',f"Faixa dos RMSE PySR: {fmt(g['rmse_min'])} a {fmt(g['rmse_max'])} h⁻¹. Construir um ranking universal entre artigos a partir desses erros não é apropriado.",'']
        else:lines+=['| PySR | Incompleto | Incompleto | Ver falhas |','']
        lines+=['### Retiradas internas e dos extremos','',
          'Diagnóstico previsto no protocolo, sem substituir o resultado principal das seis retiradas. As quatro retiradas internas correspondem a 0,25; 0,5; 1 e 2 g/L. As duas externas retiram 0,1 ou 10 g/L.',
          '', '| Procedimento | RMSE interno | MAE interno | RMSE extremos | MAE extremos |',
          '|---|---:|---:|---:|---:|']
        for name in ['Monod','Haldane','Aiba','Luong','Interpolação','Média']:
            m=a['models'][name];im=m['internal_metrics'];em=m['extreme_metrics']
            if im is not None:lines.append(f"| {name} | {fmt(im['rmse'])} | {fmt(im['mae'])} | {fmt(em['rmse'])} | {fmt(em['mae'])} |")
        for seed,m in a['pysr_seeds'].items():
            im=m['internal_metrics'];em=m['extreme_metrics']
            if im is not None:lines.append(f"| PySR, semente {seed} | {fmt(im['rmse'])} | {fmt(im['mae'])} | {fmt(em['rmse'])} | {fmt(em['mae'])} |")
        if g['complete']:
            lines.append(f"| PySR, mediana das três sementes | {fmt(g['internal_rmse_median'])} | {fmt(g['internal_mae_median'])} | {fmt(g['extreme_rmse_median'])} | {fmt(g['extreme_mae_median'])} |")
        lines+=['']
    lines+=['## Diagnóstico da extrapolação em 10 g/L','',
      'Quando 10 g/L é reservado, a maior concentração do treinamento é 2 g/L e a malha de admissibilidade termina em 2,1 g/L. Ela não verifica o ponto de 10 g/L. Uma expressão pode ser finita, positiva e limitada nessa malha e explodir além dela. Isso é uma falha de generalização do procedimento, não falha de execução. Nenhuma previsão foi removida, truncada ou usada para reescolher a expressão.',
      '', '| Linhagem | Semente | μ observado em h⁻¹ | μ previsto em h⁻¹ | Velocidade negativa | Magnitude acima do limite do treino |',
      '|---|---:|---:|---:|---|---|']
    for rec in extrapolation_diagnostics:
        if rec['S0_g_L']==10:
            lines.append(f"| {rec['strain']} | {rec['seed']} | {fmt(rec['observed_mu_h_1'])} | {fmt(rec['predicted_mu_h_1'])} | {'Sim' if rec['held_prediction_negative'] else 'Não'} | {'Sim' if rec['held_prediction_magnitude_above_training_cap'] else 'Não'} |")
    lines+=['','Expressões selecionadas nas três retiradas de 10 g/L em EM42. A variável x = S/(1 g/L) é adimensional. As expressões e suas sementes foram mantidas exatamente como registradas:','']
    for rec in extrapolation_diagnostics:
        if rec['S0_g_L']==10 and rec['strain']=='EM42':lines.append(f"- Semente {rec['seed']}: `{rec['equation_normalized_x']}`; previsão em 10 g/L = {fmt(rec['predicted_mu_h_1'])} h⁻¹.")
    lines+=['']
    lines+=['## Limites e rastreabilidade','',
      'Os seis níveis de concentração, e não as 24 réplicas, definem a cobertura cinética. As divisões se sobrepõem, não são réplicas independentes. Luong tem quatro coeficientes para cinco médias de treinamento e permanece complementar. Não foi usado AICc nesta rodada.',
      'As taxas dos autores são derivadas e arredondadas, não leituras brutas de OD. Médias e desvios-padrão foram recalculados das taxas individuais; apenas o exemplo explícito de ajuste log-linear de E. coli foi reproduzido, sem selecionar novas janelas temporais para essas linhagens.',
      f"Execuções conferidas: {counts['pysr']} buscas PySR e {counts['classic']} ajustes clássicos. Falhas de execução: {counts['pysr_failed']} e {counts['classic_failed']}, respectivamente. Falhas adicionais de finitude nas previsões PySR: {counts['pysr_prediction_failures']}. Previsões reservadas negativas do PySR: {counts['pysr_negative_reserved_predictions']}; são valores finitos, mas fisicamente inadequados. Diferença máxima do recálculo de previsões: {max_prediction_diff:.3e}; de métricas: {max_metric_diff:.3e}.",
      'Os filtros de finitude, sinal e amplitude foram aplicados aos dois procedimentos antes da seleção. A malha finita não prova validade contínua, e os orçamentos computacionais não são iguais. Todos os registros e sementes permanecem preservados.','']
    (S/'QUADRO_NOVO_TESTE.md').write_text('\n'.join(lines),encoding='utf-8')
    print(json.dumps(output['verification'],indent=2))
    print(json.dumps({s:{'models':{k:v['metrics'] for k,v in a['models'].items()},'pysr':a['pysr_summary']} for s,a in summary.items()},indent=2))

if __name__=='__main__':main()
