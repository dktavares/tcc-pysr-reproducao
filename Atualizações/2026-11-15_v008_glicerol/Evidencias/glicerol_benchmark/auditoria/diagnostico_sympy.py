"""Isola str(SymPy), reinterpretação e lambda; não importa PySR nem roda modelos."""
import csv
import glob
import json
from pathlib import Path
import numpy as np
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

root=Path(__file__).resolve().parent
source=root.parent/'resultados'/'loo_05'/'semente_42'
path=Path(glob.glob(str(source/'pysr_runs'/'*'/'hall_of_fame.csv'))[0])
with path.open(encoding='utf-8',newline='') as handle:
    row=list(csv.DictReader(handle))[8]
x=sp.Symbol('x0')
obj=parse_expr(row['Equation'],local_dict={'x0':x,'exp':sp.exp},evaluate=False)
printed=str(obj)
again=sp.sympify(printed,locals={'x0':x,'exp':sp.exp})
f=sp.lambdify(x,obj,modules='numpy')
g=sp.lambdify(x,again,modules='numpy')
samples=[]
with np.errstate(all='ignore'):
    for z in (0.,.1,1.,3.):
        a=np.float64(z)*f(np.float64(z)); b=np.float64(z)*g(np.float64(z))
        samples.append({'x':z,'mu_lambda_objeto':float(a) if np.isfinite(a) else None,
                        'mu_texto_reinterpretado':float(b) if np.isfinite(b) else None,
                        'status_objeto':'finite' if np.isfinite(a) else 'nonfinite',
                        'status_texto':'finite' if np.isfinite(b) else 'nonfinite'})
report={'sympy_version':sp.__version__,'raw_g':row['Equation'],'str_sympy_g':printed,
        'srepr_objeto':sp.srepr(obj),'diferenca_simplificada_g':str(sp.simplify(obj-again)),
        'amostras':samples,'nota':'parse_expr evaluate=False reproduz a representação investigada; não se reconstituiu o objeto em memória da execução passada. Evidência adicional: previsões/perda/diagnóstico gravados coincidem com a forma bruta.'}
out=root/'diagnostico_sympy.json'
out.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
print(json.dumps(report,ensure_ascii=False))
