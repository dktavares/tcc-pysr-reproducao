"""Independent math/stdlib audit of frozen glucose results; never fits models."""
import ast
import csv
import hashlib
import json
import math
import statistics
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
TEST = BASE / "comparacao" / "novo_teste"
RESULTS = TEST / "resultados"
TOL = {"rel_tol": 1e-12, "abs_tol": 1e-12}

def read(p):
    return json.loads(p.read_text(encoding="utf-8"))

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def expression(text, x):
    def calc(node):
        if isinstance(node, ast.Expression):
            return calc(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, int)):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id == "x":
            return x
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -calc(node.operand)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.UAdd):
            return calc(node.operand)
        if isinstance(node, ast.BinOp):
            a,b = calc(node.left),calc(node.right)
            if isinstance(node.op, ast.Add): return a+b
            if isinstance(node.op, ast.Sub): return a-b
            if isinstance(node.op, ast.Mult): return a*b
            if isinstance(node.op, ast.Div): return a/b
            if isinstance(node.op, ast.Pow): return math.pow(a,b)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and len(node.args)==1:
            if node.func.id == "exp": return math.exp(calc(node.args[0]))
        raise ValueError(ast.dump(node))
    return calc(ast.parse(text, mode="eval"))

def classic(name, x, p):
    if name == "Monod": return p[0]*x/(p[1]+x)
    if name == "Haldane": return p[0]*x/(p[1]+x+x*x/p[2])
    if name == "Aiba": return p[0]*x/(p[1]+x)*math.exp(-x/p[2])
    if name == "Luong": return p[0]*x/(p[1]+x)*max(1-x/p[2],0)**p[3]
    raise ValueError(name)

def metric(y, p):
    errors = [b-a for a,b in zip(y,p)]
    assert len(errors)==len(y)==len(p)
    return {"rmse":math.sqrt(math.fsum(e*e for e in errors)/len(errors)),
            "mae":math.fsum(abs(e) for e in errors)/len(errors)}

def linear(x,y,v):
    if v<=x[0]: return y[0]
    if v>=x[-1]: return y[-1]
    i=next(i for i in range(len(x)-1) if x[i]<=v<=x[i+1])
    return y[i]+(y[i+1]-y[i])*(v-x[i])/(x[i+1]-x[i])

def run():
    m=read(RESULTS/'manifesto_antes_dos_ajustes.json')
    source=read(TEST/'dados_conferidos.json')
    summary=read(TEST/'sintese'/'resumo_novo_teste.json')
    hash_checks = {
        "protocol_sha256":digest(TEST.parent/'PROTOCOLO_NOVO_TESTE.md'),
        "script_sha256":digest(TEST/'executar_novo_teste.py'),
        "extraction_sha256":digest(TEST/'extrair_fonte.py'),
        "data_sha256":digest(TEST/'dados_conferidos.json'),
        "workbook_sha256":digest(TEST/'fonte_original.xlsx'),
    }
    assert all(v==m[k] for k,v in hash_checks.items())
    assert summary['manifest']==m
    numbers={"pysr":0,"classic":0,"pysr_execution_failures":0,"classic_execution_failures":0}
    differences=[];invalid=[];groups={};selection_checks=0
    def compare(a,b,context):
        assert math.isfinite(a) and math.isfinite(b),(context,a,b)
        assert math.isclose(a,b,**TOL),(context,a,b)
        differences.append({"context":context,"absolute":abs(a-b),"relative":abs(a-b)/max(abs(a),abs(b),1e-300)})
    for strain in ['EM42','EM42_deltaDelta']:
        pts=[p for p in source['points'] if p['strain']==strain]
        x=[p['S0_g_L'] for p in pts];y=[p['mu_mean_h_1'] for p in pts]
        assert x==[.1,.25,.5,1.,2.,10.]
        arrays={name:[] for name in ['Monod','Haldane','Aiba','Luong','Média','Interpolação']}
        seeds={str(s):[] for s in [42,43,44]}
        for held in range(6):
            folder=RESULTS/strain/f'loo_{held+1:02d}'
            c=read(folder/'classicos.json')
            xt=[v for i,v in enumerate(x) if i!=held];yt=[v for i,v in enumerate(y) if i!=held]
            assert c['train_S0_g_L']==xt and c['train_mu_h_1']==yt
            assert c['held_index']==held and c['held_S0_g_L']==x[held] and c['held_mu_h_1']==y[held]
            assert c['protocol_sha256']==m['protocol_sha256']
            assert len(c['models'])==4
            for record in c['models']:
                numbers['classic']+=1
                assert not record['failed']
                name=record['model'];p=record['parameters']
                predictions=[classic(name,v,p) for v in x]
                for i,(a,b) in enumerate(zip(predictions,record['predictions_mu_h_1'])):
                    compare(a,b,f'{strain}:{held}:{name}:prediction:{i}')
                for key,value in metric([v for i,v in enumerate(y) if i!=held],
                                        [v for i,v in enumerate(predictions) if i!=held]).items():
                    compare(value,record['train'][key],f'{strain}:{held}:{name}:train:{key}')
                for key,value in metric([y[held]],[predictions[held]]).items():
                    compare(value,record['evaluation'][key],f'{strain}:{held}:{name}:held:{key}')
                valid=[a for a in record['attempts'] if a.get('admissible')]
                assert record['selected_initialization']==min(valid,key=lambda a:a['sse'])['initialization']
                arrays[name].append(predictions[held])
                if predictions[held]<0 or not math.isfinite(predictions[held]):invalid.append((strain,name,held,predictions[held]))
            refs=c['references'];mean=math.fsum(yt)/len(yt)
            for i,v in enumerate(x):
                compare(mean,refs['mean_predictions_mu_h_1'][i],f'{strain}:{held}:mean:{i}')
                compare(linear(xt,yt,v),refs['linear_flat_predictions_mu_h_1'][i],f'{strain}:{held}:linear:{i}')
            arrays['Média'].append(mean);arrays['Interpolação'].append(linear(xt,yt,x[held]))
            for seed in [42,43,44]:
                numbers['pysr']+=1
                sf=folder/f'semente_{seed}'
                r=read(sf/'resultado.json')
                assert not r['failed']
                assert r['train_S0_g_L']==xt and r['train_mu_h_1']==yt
                assert r['held_index']==held and r['seed']==seed and r['protocol_sha256']==m['protocol_sha256']
                predictions=[expression(r['equation_normalized_x'],v) for v in x]
                for i,(a,b) in enumerate(zip(predictions,r['predictions_mu_h_1'])):
                    compare(a,b,f'{strain}:{held}:PySR{seed}:prediction:{i}')
                for key,value in metric([y[held]],[predictions[held]]).items():
                    compare(value,r['evaluation'][key],f'{strain}:{held}:PySR{seed}:held:{key}')
                with (sf/'candidatas.csv').open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
                admissible=[(i,row) for i,row in enumerate(rows) if row['admissible']=='True']
                bestloss=min(float(row['loss']) for _,row in admissible)
                eligible=[(i,row) for i,row in admissible if float(row['loss'])<=1.5*bestloss]
                index,row=max(eligible,key=lambda item:float(item[1]['score']))
                assert index==r['selected_index']
                assert sum(v['selected']=='True' for v in rows)==1 and row['selected']=='True'
                selection_checks+=1
                seeds[str(seed)].append(predictions[held])
                if predictions[held]<0 or not math.isfinite(predictions[held]):invalid.append((strain,f'PySR{seed}',held,predictions[held]))
        g={'models':{},'pysr_seeds':{}}
        for name,predictions in arrays.items():
            out=metric(y,predictions);cached=summary['strains'][strain]['models'][name]
            assert len(predictions)==6
            for key,value in out.items():compare(value,cached['metrics'][key],f'{strain}:{name}:aggregate:{key}')
            g['models'][name]={'metrics':out,'predictions':predictions}
        for seed,predictions in seeds.items():
            out=metric(y,predictions);cached=summary['strains'][strain]['pysr_seeds'][seed]
            assert len(predictions)==6
            for key,value in out.items():compare(value,cached['metrics'][key],f'{strain}:PySR{seed}:aggregate:{key}')
            g['pysr_seeds'][seed]={'metrics':out,'predictions':predictions}
        rmse=[v['metrics']['rmse'] for v in g['pysr_seeds'].values()]
        mae=[v['metrics']['mae'] for v in g['pysr_seeds'].values()]
        medians={'rmse_median':statistics.median(rmse),'rmse_min':min(rmse),'rmse_max':max(rmse),'mae_median':statistics.median(mae)}
        for key,value in medians.items():compare(value,summary['strains'][strain]['pysr_summary'][key],f'{strain}:summary:{key}')
        g['pysr_summary']=medians;groups[strain]=g
    assert numbers['pysr']==36 and numbers['classic']==48
    code=ast.parse((TEST/'executar_novo_teste.py').read_text(encoding='utf-8'))
    fit=next(n for n in code.body if isinstance(n,ast.FunctionDef) and n.name=='pysr_fit')
    used={n.id for n in ast.walk(fit) if isinstance(n,ast.Name)}
    assert not ({'held','evaluation','held_mu_h_1'} & used)
    assert selection_checks==36
    return {'status':'passed_independent_math_audit','counts':numbers,'hashes':hash_checks,
            'selection_checks':selection_checks,'pysr_selection_no_held_error_reference':True,
            'training_only_baselines_verified':True,'six_predictions_per_group_verified':True,
            'invalid_held_predictions':[{'strain':a,'method':b,'held_index':c,'prediction':d} for a,b,c,d in invalid],
            'held_nonfinite_count':sum(not math.isfinite(d) for _,_,_,d in invalid),
            'held_negative_count':sum(d<0 for _,_,_,d in invalid),
            'max_absolute_difference':max(d['absolute'] for d in differences),
            'max_relative_difference':max(d['relative'] for d in differences),
            'absolute_difference_max_case':max(differences,key=lambda d:d['absolute']),
            'tolerance':TOL,'strains':groups,'checks_count':len(differences),
            'note':'Huge extrapolation errors retained. Absolute roundoff can be large at 1e42 scale; compare relative and absolute tolerances.'}

if __name__=='__main__':
    audit=run()
    dest=Path(__file__).with_name('AUDITORIA_RESULTADOS_GLICOSE.json')
    dest.write_text(json.dumps(audit,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({k:audit[k] for k in ['status','counts','selection_checks','held_negative_count','held_nonfinite_count','max_absolute_difference','max_relative_difference','checks_count']},ensure_ascii=False))
