"""Cópia derivada das expressões brutas, sem alterar seleções nem executar GP."""
import ast
import csv
import json
from pathlib import Path
import numpy as np
from auditar_independente import build_expr, close, read, sha, val, RESULT, HERE, SEEDS, X


class Rename(ast.NodeTransformer):
    def visit_Name(self, node):
        if node.id == 'x0':
            return ast.copy_location(ast.Name(id='x',ctx=ast.Load()),node)
        return node


records=[]
diff=[]
selected_diff=[]
for h in range(9):
    for seed in SEEDS:
        folder=RESULT/f'loo_{h+1:02d}'/f'semente_{seed}'
        original=read(folder/'resultado.json')
        paths=list((folder/'pysr_runs').glob('*/hall_of_fame.csv'))
        if len(paths)!=1: raise RuntimeError(f'Hall of Fame: {folder}: {len(paths)} arquivos')
        path=paths[0]
        with path.open(encoding='utf-8',newline='') as f:
            rows=list(csv.DictReader(f))
        if len(rows)!=len(original['candidates']): raise RuntimeError(f'contagem diferente em {folder}')
        for i,(row,c) in enumerate(zip(rows,original['candidates'])):
            raw=row['Equation']
            tree=Rename().visit(ast.parse(raw.replace('^','**'),mode='eval'))
            ast.fix_missing_locations(tree)
            literal='x * ('+ast.unparse(tree.body)+')'
            f0=build_expr(raw)
            f1=build_expr(literal)
            selected=any(item.get('selected_index')==i for item in original['selections'].values())
            fs=build_expr(c['equation_normalized_x']) if selected else None
            for x in [*X,*np.linspace(0,3.15,2001)]:
                v0=val(lambda z:z*f0(z),x);v1=val(f1,x)
                if not close(v0,v1,rtol=1e-12,atol=1e-14): diff.append({'loo':h+1,'seed':seed,'index':i,'x':float(x),'raw':v0,'derivada':v1})
                if selected:
                    vs=val(fs,x)
                    if not close(v0,vs,rtol=1e-5,atol=1e-11): selected_diff.append({'loo':h+1,'seed':seed,'index':i,'x':float(x),'raw':v0,'texto_original':vs})
            records.append({'loo':h+1,'semente':seed,'candidate_index':i,
                            'complexity_g':int(row['Complexity']),'loss_train':float(row['Loss']),
                            'hall_of_fame_path':str(path.relative_to(RESULT)), 'hall_of_fame_sha256':sha(path),
                            'resultado_json_sha256':sha(folder/'resultado.json'),
                            'equation_g_raw':raw,'mu_x_derivada':literal,
                            'selected_principal':original['selections']['principal_0_315_g_L'].get('selected_index')==i,
                            'selected_ablacao':original['selections']['ablacao_local'].get('selected_index')==i})
if len(records)!=374 or diff or selected_diff:
    raise RuntimeError(f'derivação recusada: contagem={len(records)} divergências={diff[:10]} selecionadas={selected_diff[:10]}')
out={'descricao':'Cópia derivada a partir do Hall of Fame; x=S/(100 g/L), μ=x*g. Python: ** é potência; square(z)=z*z; exp=exponencial. Não substituir os arquivos originais nem interpretar uma candidata como selecionada se as flags forem falsas.',
     'registros':len(records),'checagem':'cada expressão derivada comparada com o bruto nos 9 níveis e em 2001 pontos entre 0 e 3,15; texto original das selecionadas comparado na mesma malha; tratamento IEEE de não finitos, sem truncar',
     'registros_individuais':records}
target=HERE/'expressoes_derivadas_hof.json'
target.write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
print(json.dumps({'registros':len(records),'divergencias':len(diff),'sha256':sha(target),'caminho':str(target)},ensure_ascii=False))
