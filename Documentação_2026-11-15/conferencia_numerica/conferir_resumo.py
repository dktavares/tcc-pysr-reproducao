from pathlib import Path
import json,math,statistics,hashlib
B=Path(__file__).resolve().parent
C=B.parent/'estudos_de_sensibilidade'
J=json.loads((C/'analises/03_resumo_dez_sementes_e_ruido/resumo_dez_sementes.json').read_text(encoding='utf-8'))
checks=[]
for name,r in J['linhagens'].items():
 for rule,pr in r['previsoes'].items():
  # Infer the reference from the preserved original data, not from the report's metrics.
  d=json.loads((C.parents[1]/'Atualizações/2026-11-15_v008_glicerol/Evidencias/base_v007/comparacao/novo_teste/dados_conferidos.json').read_text(encoding='utf-8'))
  y=[p['mu_mean_h_1'] for p in d['points'] if p['strain']==name]
  got={m:math.sqrt(sum((a-b)**2 for a,b in zip(v,y))/len(y)) for m,v in pr.items()}
  expected=r['resultado'][rule]
  for m,v in got.items():
   e=expected['rmse'][m]
   assert (e is None and not math.isfinite(v)) or math.isclose(v,e,rel_tol=1e-10,abs_tol=1e-12),(name,rule,m,v,e)
  med=statistics.median([got[f'PySR {s}'] if math.isfinite(got[f'PySR {s}']) else math.inf for s in range(42,52)])
  assert math.isclose(med,expected['pysr_mediana_10'],rel_tol=1e-10)
  checks.append(dict(strain=name,rule=rule,rmse_pysr_10=med,rmse_monod=got['Monod']))
count_g=len(list((C/'analises/02_sementes_adicionais_glicose/resultados').glob('EM*/loo_*/semente_*/resultado.json')))
assert count_g==84,count_g
report={'scope':'Recalculation from archived predictions; not full candidate/selection audit, no model execution','glucose_new_records':count_g,'checks':checks}
(B/'CONFERENCIA_NUMERICA_PARCIAL.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
