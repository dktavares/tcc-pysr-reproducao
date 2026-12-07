"""Auditoria numérica independente; não executa ajustes nem importa o runner.

Uso: python auditar_independente.py [--parcial]
Sem --parcial requer os 27 JSONs, 36 ajustes, 576 tentativas e resumo.
Saídas somente nesta pasta. A avaliação AST não executa código das expressões.
"""
import ast
import csv
import hashlib
import json
import math
import operator
import statistics
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
ROOT = BASE.parent.parent
RESULT = BASE / 'resultados'
ARMS = ('principal_0_315_g_L', 'ablacao_local')
SEEDS = (42, 43, 44)
MODELS = ('Monod', 'Haldane', 'Aiba', 'Luong')
FILES = {
    'dados_sha256': BASE / 'dados_candidato.json',
    'protocolo_sha256': BASE / 'PROTOCOLO_GLICEROL.md',
    'runner_sha256': BASE / 'executar_glicerol.py',
    'fonte_html_sha256': BASE.parent / 'glicerol_fonte' / 'Sadhukhan_2016_original_PMC.html',
    'auditoria_sha256': BASE.parent / 'glicerol_fonte' / 'AUDITORIA_ELEGIBILIDADE_TERRA.md',
    'adendo_fonte_sha256': BASE.parent / 'glicerol_fonte' / 'ADENDO_FONTE_ARQUIVADA.md',
    'dados_conferidos_sha256': BASE.parent / 'glicerol_fonte' / 'dados_comerciais_conferidos.json',
}
S = [1, 2, 3, 5, 10, 15, 20, 25, 30]
X = [s / 10 for s in S]
Y = [.025, .035, .038, .050, .057, .045, .041, .030, .029]
issues = []
checks = 0


def check(ok, loc, detail):
    global checks
    checks += 1
    if not ok:
        issues.append({'local': loc, 'detalhe': detail})


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def close(a, b, rtol=2e-6, atol=1e-12):
    if a is None or b is None:
        return a is None and b is None
    return math.isfinite(a) and math.isfinite(b) and abs(a-b) <= atol + rtol * max(abs(a), abs(b))


def cmpnum(a, b, loc, rtol=2e-6, atol=1e-12):
    check(close(a, b, rtol, atol), loc, f'calculado={a!r}; registrado={b!r}')


def build_expr(expression):
    ops = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
           ast.Div: operator.truediv, ast.Pow: operator.pow}
    def compile_node(n):
        if isinstance(n, ast.Expression):
            return compile_node(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            v = float(n.value)
            return lambda x: v
        if isinstance(n, ast.Name) and n.id in ('x', 'x0'):
            return lambda x: x
        if isinstance(n, ast.UnaryOp) and type(n.op) in (ast.UAdd, ast.USub):
            f = compile_node(n.operand)
            return (lambda x: f(x)) if isinstance(n.op, ast.UAdd) else (lambda x: -f(x))
        if isinstance(n, ast.BinOp) and type(n.op) in ops:
            f, g, op = compile_node(n.left), compile_node(n.right), ops[type(n.op)]
            return lambda x: op(f(x), g(x))
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ('exp', 'square') and len(n.args) == 1 and not n.keywords:
            f = compile_node(n.args[0])
            return (lambda x: np.exp(f(x))) if n.func.id == 'exp' else (lambda x: np.square(f(x)))
        raise ValueError('nó AST não permitido: ' + ast.dump(n))
    return compile_node(ast.parse(expression.replace('^', '**'), mode='eval'))


def val(f, x):
    try:
        with np.errstate(all='ignore'):
            v = f(np.float64(x))
        if isinstance(v, complex) or not math.isfinite(v):
            return None
        return float(v)
    except (ArithmeticError, ValueError, OverflowError, TypeError):
        return None


def curve(name, p):
    def f(x):
        a, k = p[:2]
        result = a*x/(k+x)
        if name == 'Haldane':
            return a*x/(k+x+x*x/p[2])
        if name == 'Aiba':
            return result*math.exp(-x/p[2])
        if name == 'Luong':
            return result*max(1-x/p[2], 0)**p[3]
        return result
    return f


def grid(f, top, cap):
    vals = [val(f, x) for x in np.linspace(0., top, 2001)]
    finite = all(v is not None for v in vals)
    low = min(vals) if finite else None
    high = max(vals) if finite else None
    return {'finite': finite, 'nonnegative': finite and low >= -1e-8,
            'amplitude_ok': finite and high <= cap,
            'admissible': finite and low >= -1e-8 and high <= cap,
            'minimum_h_1': low, 'maximum_h_1': high, 'cap_h_1': cap}


def diag_check(own, recorded, loc, top):
    for key in ('finite', 'nonnegative', 'amplitude_ok', 'admissible'):
        check(own[key] == recorded.get(key), loc, f'{key}: calculado={own[key]}, registrado={recorded.get(key)}')
    for key in ('minimum_h_1', 'maximum_h_1', 'cap_h_1'):
        cmpnum(own[key], recorded.get(key), loc + '/' + key)
    cmpnum(recorded.get('domain_x', [None, None])[0], 0.0, loc + '/domain_min')
    cmpnum(recorded.get('domain_x', [None, None])[1], top, loc + '/domain_max')
    check(recorded.get('continuous_validity_proved') is False, loc, 'malha não prova validade contínua')


def mse_metric(ys, preds):
    valid = [p is not None and math.isfinite(p) for p in preds]
    neg = sum(p < 0 for p, ok in zip(preds, valid) if ok)
    if not all(valid):
        return {'complete': False, 'n_total': len(ys), 'n_finite': sum(valid), 'n_negative': neg,
                'rmse_h_1': None, 'mae_h_1': None}
    errors = [p-y for p, y in zip(preds, ys)]
    return {'complete': True, 'n_total': len(ys), 'n_finite': len(ys), 'n_negative': neg,
            'rmse_h_1': math.sqrt(math.fsum(e*e for e in errors)/len(errors)),
            'mae_h_1': math.fsum(abs(e) for e in errors)/len(errors)}


def metric_compare(calc, got, loc):
    for k in ('complete', 'n_total', 'n_finite', 'n_negative'):
        check(calc[k] == got.get(k), loc, f'{k}: {calc[k]} vs {got.get(k)}')
    for k in ('rmse_h_1', 'mae_h_1'):
        cmpnum(calc[k], got.get(k), loc + '/' + k)


def predictions_compare(f, got, status, loc):
    for i, x in enumerate(X):
        p = val(f, x)
        cmpnum(p, got[i], f'{loc}/pred_{i+1}', rtol=1e-5, atol=1e-11)
        if p is not None:
            check(status[i] == 'finite', loc, f'status incorreto índice {i}')
        else:
            check(status[i] != 'finite', loc, f'não finito marcado como finite índice {i}')


def audit(partial=False):
    gate = read(BASE / 'GATE_OK.json')
    hashes = {k: sha(p) for k, p in FILES.items()}
    check(gate.get('approved') is True and bool(gate.get('approval_note')), 'gate', 'gate não aprovado')
    for k in FILES:
        check(gate.get(k) == hashes[k], 'gate/' + k, f'hash atual {hashes[k]} != gate {gate.get(k)}')
    data = read(FILES['dados_sha256'])
    validated = read(FILES['dados_conferidos_sha256'])
    check(data['S_g_100mL'] == S and data['mu_h_1'] == Y, 'dados', 'série divergente do protocolo')
    check(validated['S'] == S and validated['mu'] == Y, 'dados_conferidos', 'transcrição divergente')
    check(data['fonte_html_sha256'] == hashes['fonte_html_sha256'] == validated['fonte_sha256'], 'fonte', 'hash HTML divergente')
    manifest = read(RESULT / 'manifesto_antes_dos_ajustes.json')
    check(manifest['hashes'] == hashes, 'manifesto', 'hashes diferentes')
    for k, v in [('expected_pysr_searches', 27), ('expected_classic_family_folds', 36), ('expected_classic_initializations', 576)]:
        check(manifest.get(k) == v, 'manifesto', f'{k} deve ser {v}')
    found_c = list(RESULT.glob('loo_*/classicos.json'))
    found_p = list(RESULT.glob('loo_*/semente_*/resultado.json'))
    if not partial:
        check(len(found_c) == 9, 'contagem', f'arquivos clássicos={len(found_c)}; esperado 9')
        check(len(found_p) == 27, 'contagem', f'arquivos GP={len(found_p)}; esperado 27, não 54')
        check((RESULT/'ajustes_concluidos.json').exists(), 'contagem', 'ausente ajustes_concluidos.json')
        check((RESULT/'sintese'/'resumo.json').exists(), 'contagem', 'ausente síntese/resumo.json')
    aggregate = {arm: {name: [None]*9 for name in (*MODELS, 'media', 'interpolacao', *(f'PySR_{s}' for s in SEEDS))} for arm in ARMS}
    nmodel = nattempt = ncandidate = 0
    selection_stats = {arm: {'classicos_limite': [], 'classicos_sem_convergencia': [], 'pysr_negativos': []} for arm in ARMS}
    for h in range(9):
        folder = RESULT / f'loo_{h+1:02d}'
        cp = folder/'classicos.json'
        if not cp.exists():
            if not partial: check(False, str(cp), 'ausente')
            continue
        obj = read(cp)
        tx, ty = [x for i,x in enumerate(X) if i != h], [y for i,y in enumerate(Y) if i != h]
        tops = {ARMS[0]: 3.15, ARMS[1]: 1.05*max(tx)}
        cap = max(2*max(ty), max(ty)+.05)
        def meta(o, loc):
            check(o.get('manifest_hashes') == hashes, loc, 'manifest_hashes divergem')
            check(o.get('held_index_zero_based') == h, loc, 'índice de reserva diverge')
            check(o.get('extrapolation') == (h in (0,8)), loc, 'classe interpolação/extrapolação diverge')
            cmpnum(o.get('held_S_g_L'), 100*X[h], loc + '/held_S')
            for j, v in enumerate(o.get('x_all', [])):
                if j < len(X): cmpnum(v, X[j], loc + '/x_all')
            check(len(o.get('x_all', [])) == 9, loc, 'x_all não contém 9 valores')
            check(len(o.get('train_S_g_L', [])) == 8, loc, 'treino não contém 8 concentrações')
            for a,b in zip(o.get('train_S_g_L', []), tx): cmpnum(a,100*b,loc+'/train_S')
        meta(obj, str(cp))
        names = [m['model'] for m in obj['models']]
        check(sorted(names) == sorted(MODELS), str(cp), 'famílias ausentes/duplicadas: '+repr(names))
        mean = math.fsum(ty)/8
        def interp(z):
            if z <= tx[0]: return ty[0]
            if z >= tx[-1]: return ty[-1]
            for j in range(7):
                if tx[j] <= z <= tx[j+1]:
                    return ty[j] + (ty[j+1]-ty[j])*(z-tx[j])/(tx[j+1]-tx[j])
        refs = obj['references']
        cmpnum(mean, refs['media_treino'], str(cp)+'/media')
        for j, z in enumerate(X):
            cmpnum(mean, refs['previsoes_media_h_1'][j], str(cp)+'/media_pred')
            cmpnum(interp(z), refs['previsoes_interpolacao_extensao_constante_h_1'][j], str(cp)+'/interp_pred')
        for arm in ARMS:
            aggregate[arm]['media'][h], aggregate[arm]['interpolacao'][h] = mean, interp(X[h])
        for model in obj['models']:
            nmodel += 1
            name = model['model']; loc = f'{cp}/{name}'
            attempts = model['attempts']; nattempt += len(attempts)
            check(len(attempts) == 16 and sorted(a['initialization'] for a in attempts) == list(range(16)), loc, 'tentativas incompletas/duplicadas')
            all_good = {arm: [] for arm in ARMS}
            for a in attempts:
                if a.get('failed'):
                    check(False, loc, f'tentativa {a["initialization"]} falhou: {a.get("error")}')
                    continue
                p = a['parameters']; f = curve(name, p)
                check(len(p) == {'Monod':2, 'Haldane':3, 'Aiba':3, 'Luong':4}[name], loc, 'número de coeficientes')
                lo = [1e-5,1e-4]+([max(tx)*(1+1e-6) if name=='Luong' else 1e-4] if len(p)>=3 else [])+([.05] if len(p)==4 else [])
                hi = [10.,100.]+([100.] if len(p)>=3 else [])+([5.] if len(p)==4 else [])
                check(all(l-1e-10 <= q <= u+1e-10 for q,l,u in zip(p,lo,hi)),loc,'parâmetro fora de limites')
                actual_boundary = [i for i,(q,l,u) in enumerate(zip(p,lo,hi)) if q-l <= 1e-5*max(l,1e-8) or u-q <= 1e-5*u]
                check(actual_boundary == a['boundary_indices_zero_based'],loc,'índices nos limites divergentes')
                sse = math.fsum((val(f,x)-y)**2 for x,y in zip(tx,ty))
                cmpnum(sse, a['sse_train_h_2'], loc+'/sse')
                for arm in ARMS:
                    d = grid(f,tops[arm],cap)
                    diag_check(d,a['diagnostic'][arm],loc+'/'+arm,tops[arm])
                    if d['admissible'] and math.isfinite(sse): all_good[arm].append((sse,a))
            for arm in ARMS:
                sel = model['selections'][arm]
                if not all_good[arm]:
                    check(sel['failed'] is True,loc+'/'+arm,'seleção deveria falhar')
                    continue
                best = min(all_good[arm],key=lambda v:v[0])[1]
                check(sel['failed'] is False,loc+'/'+arm,'seleção falhou apesar de candidatas')
                if sel['failed']: continue
                check(sel['selected_initialization'] == best['initialization'],loc+'/'+arm,'não selecionou menor SSE admissível')
                check(sel['parameters'] == best['parameters'],loc+'/'+arm,'parâmetros selecionados diferentes da tentativa')
                check(sel['boundary_indices_zero_based'] == best['boundary_indices_zero_based'],loc+'/'+arm,'limites selecionados divergentes')
                check(sel['success_flag'] == best['success_flag'],loc+'/'+arm,'status convergência selecionada divergente')
                if best['boundary_indices_zero_based']:
                    selection_stats[arm]['classicos_limite'].append({'loo': h+1, 'modelo': name, 'indices_zero_based':best['boundary_indices_zero_based']})
                if not best['success_flag']:
                    selection_stats[arm]['classicos_sem_convergencia'].append({'loo':h+1,'modelo':name})
                f = curve(name,best['parameters'])
                predictions_compare(f,sel['predictions_mu_h_1'],sel['prediction_status'],loc+'/'+arm)
                metric_compare(mse_metric(ty,[val(f,x) for x in tx]),sel['train'],loc+'/'+arm+'/train')
                aggregate[arm][name][h] = val(f,X[h])
        for seed in SEEDS:
            pp = folder/f'semente_{seed}'/'resultado.json'
            if not pp.exists():
                if not partial: check(False,str(pp),'ausente')
                continue
            item = read(pp); meta(item,str(pp))
            check(item.get('seed') == seed,str(pp),'semente divergente')
            check(item.get('failed') is False,str(pp),'busca falhou ou timeout')
            if item.get('failed'): continue
            cand = item['candidates']; ncandidate += len(cand)
            check(item['candidate_count'] == len(cand),str(pp),'contagem de candidatas divergente')
            hof = list((pp.parent/'pysr_runs').glob('*/hall_of_fame.csv'))
            check(len(hof)==1,str(pp),f'Hall of Fame encontrado(s): {len(hof)}')
            rows = list(csv.DictReader(hof[0].open(encoding='utf-8'))) if len(hof)==1 else []
            check(len(rows)==len(cand),str(pp),'quantidade Hall of Fame diverge')
            valid = {arm: [] for arm in ARMS}
            for i,c in enumerate(cand):
                loc = f'{pp}/candidate_{i}'
                check(c['candidate_index']==i,loc,'índice fora da ordem')
                if i<len(rows):
                    check(int(rows[i]['Complexity'])==c['complexity_g'],loc,'complexidade difere do Hall of Fame')
                    cmpnum(float(rows[i]['Loss']),c['loss_train'],loc+'/hof_loss',rtol=1e-12,atol=1e-18)
                try:
                    literal = build_expr(c['equation_normalized_x'])
                    g_raw = build_expr(rows[i]['Equation'])
                    f = lambda x, g=g_raw: x*g(x)
                except Exception as exc:
                    check(False,loc,f'expressão não suportada: {exc!r}')
                    continue
                preds = [val(f,x) for x in tx]
                literal_preds = [val(literal,x) for x in tx]
                for j,(raw,transcribed) in enumerate(zip(preds,literal_preds)):
                    if not close(raw,transcribed,rtol=1e-5,atol=1e-11):
                        check(False,loc+'/transcricao',f'treino {j+1}: bruto={raw!r}; equação registrada={transcribed!r}')
                weights = [(x/max(tx))**2 for x in tx]
                if all(v is not None for v in preds):
                    loss = math.fsum(w*((p/x)-(y/x))**2 for w,p,y,x in zip(weights,preds,ty,tx))/math.fsum(weights)
                    cmpnum(loss,c['loss_train'],loc+'/weighted_loss',rtol=5e-5,atol=1e-15)
                else:
                    check(False,loc,'previsão não finita no treino')
                try:
                    score = float(c['score_original_repr'])
                    expected_status = 'nan' if math.isnan(score) else ('+inf' if score==math.inf else ('-inf' if score==-math.inf else 'finite'))
                    check(expected_status == c['score_status'],loc,'status do score diverge da representação')
                    if expected_status == 'finite': cmpnum(score,c['score_original'],loc+'/score',rtol=0,atol=0)
                    else: check(c['score_original'] is None,loc,'score não finito deve ser null')
                except (ValueError,TypeError,KeyError) as exc:
                    check(False,loc,f'score inválido {exc!r}'); continue
                for arm in ARMS:
                    d = grid(f,tops[arm],cap)
                    diag_check(d,c['diagnostic'][arm],loc+'/'+arm,tops[arm])
                    if d['admissible'] and math.isfinite(c['loss_train']) and expected_status != 'nan':
                        valid[arm].append((c,score,f))
            for arm in ARMS:
                sel = item['selections'][arm]; group = valid[arm]
                if not group:
                    check(sel['failed'] is True,str(pp)+'/'+arm,'seleção deveria falhar')
                    continue
                ml = min(c['loss_train'] for c,score,f in group)
                eligible = [(c,score,f) for c,score,f in group if c['loss_train']<=1.5*ml]
                best,score,f = max(eligible,key=lambda t:t[1])
                check(sel['failed'] is False,str(pp)+'/'+arm,'seleção falhou apesar de candidatas')
                if sel['failed']: continue
                check(sel['selected_index']==best['candidate_index'],str(pp)+'/'+arm,'score original não selecionou índice esperado')
                check(sel['admissible_count']==len(group) and sel['eligible_count']==len(eligible),str(pp)+'/'+arm,'contagens de seleção divergentes')
                check(sel['equation_normalized_x']==best['equation_normalized_x'],str(pp)+'/'+arm,'expressão selecionada diverge')
                literal = build_expr(best['equation_normalized_x'])
                for j, x in enumerate(X):
                    cmpnum(val(literal,x),val(f,x),str(pp)+'/'+arm+'/formula_transcrita_'+str(j+1),rtol=1e-5,atol=1e-11)
                predictions_compare(f,sel['predictions_mu_h_1'],sel['prediction_status'],str(pp)+'/'+arm)
                metric_compare(mse_metric(ty,[val(f,x) for x in tx]),sel['train'],str(pp)+'/'+arm+'/train')
                aggregate[arm][f'PySR_{seed}'][h] = val(f,X[h])
                if aggregate[arm][f'PySR_{seed}'][h] is not None and aggregate[arm][f'PySR_{seed}'][h] < 0:
                    selection_stats[arm]['pysr_negativos'].append({'loo':h+1,'semente':seed,'previsao_h_1':aggregate[arm][f'PySR_{seed}'][h]})
    if not partial:
        check(nmodel==36 and nattempt==576,'contagens',f'família-divisão={nmodel}, tentativas={nattempt}; esperado 36 e 576')
        summary_path=RESULT/'sintese'/'resumo.json'
        if summary_path.exists():
            summary=read(summary_path)
            check(summary['hashes']==hashes,'síntese','hashes divergentes')
            for arm in ARMS:
                metrics = {}
                for name,preds in aggregate[arm].items():
                    got=summary['resumo'][arm][name]
                    metrics[name]=mse_metric(Y,preds)
                    metric_compare(metrics[name],got,f'síntese/{arm}/{name}')
                    metric_compare(mse_metric(Y[1:8],preds[1:8]),got['internas_7'],f'síntese/{arm}/{name}/internas')
                    metric_compare(mse_metric([Y[0],Y[-1]],[preds[0],preds[-1]]),got['extremas_2'],f'síntese/{arm}/{name}/extremas')
                sm=summary['resumo'][arm]['PySR_mediana_sementes']
                ms=[metrics[f'PySR_{s}'] for s in SEEDS]
                n=sum(m['complete'] for m in ms)
                check(sm['n_complete_seeds']==n,f'síntese/{arm}','número de sementes completas divergente')
                if n==3:
                    for k in ('rmse_h_1','mae_h_1'):
                        values=[m[k] for m in ms]
                        cmpnum(statistics.median(values),sm[k],f'síntese/{arm}/mediana/{k}')
                        for a,b in zip([min(values),max(values)],sm[k.replace('_h_1','_min_max_h_1')]): cmpnum(a,b,f'síntese/{arm}/faixa/{k}')
                    for k in ('rmse','mae'):
                        for segment,ids in [('internas_7',list(range(1,8))),('extremas_2',[0,8])]:
                            vals=[mse_metric([Y[i] for i in ids],[aggregate[arm][f'PySR_{s}'][i] for i in ids])[k+'_h_1'] for s in SEEDS]
                            cmpnum(statistics.median(vals),sm[k+'_'+segment+'_mediana_h_1'],f'síntese/{arm}/{segment}/{k}')
                else:
                    check(sm.get('rmse_h_1') is None and sm.get('mae_h_1') is None,f'síntese/{arm}','mediana inadequada de sementes incompletas')
            points_path=RESULT/'sintese'/'previsoes_reservadas.json'
            if points_path.exists():
                rows=read(points_path)
                check(len(rows)==2*9*9,'síntese/previsões',f'{len(rows)} linhas; esperado 162')
                seen=set()
                for row in rows:
                    arm,name,h=row['arm'],row['model'],row['held_index']-1
                    key=(arm,name,h); check(key not in seen,'síntese/previsões','linha duplicada '+repr(key)); seen.add(key)
                    pred=aggregate[arm][name][h]
                    cmpnum(pred,row['mu_previsto_h_1'],'síntese/previsões/'+repr(key))
                    cmpnum(Y[h],row['mu_observado_h_1'],'síntese/previsões/observado')
                    cmpnum(None if pred is None else pred-Y[h],row['erro_h_1'],'síntese/previsões/erro')
                    check(row['classe']==('extrema' if h in (0,8) else 'interna'),'síntese/previsões','classe incorreta')
            else: check(False,'síntese/previsões','arquivo ausente')
        published_path = RESULT/'sintese'/'curvas_publicadas_diagnostico.json'
        if published_path.exists():
            pub = read(published_path)
            for name,pars in {'Monod':[.043,.409], 'Haldane':[.156,6.721,7.513], 'Aiba':[.118,4.310,22.470]}.items():
                f=curve(name,pars); pp=[val(f,float(s)) for s in S]; errors=[p-y for p,y in zip(pp,Y)]
                for p,q in zip(pp,pub[name]['mu_previsto_h_1']): cmpnum(p,q,'curvas_publicadas/'+name)
                cmpnum(math.sqrt(math.fsum(e*e for e in errors)/9),pub[name]['rmse_absoluto_proprio_h_1'],'curvas_publicadas/'+name+'/RMSE')
                cmpnum(math.sqrt(math.fsum((e/y)**2 for e,y in zip(errors,Y))/9),pub[name]['rmse_residuo_relativo_proprio_adimensional'],'curvas_publicadas/'+name+'/RMSE_relativo')
        else: check(False,'curvas_publicadas','arquivo diagnóstico ausente')
    return {'status': 'PARCIAL' if partial else ('APROVADO_NUMERICAMENTE' if not issues else 'FALHOU'),
            'checks':checks, 'divergencias':issues, 'hashes_congelados':hashes,
            'contagens':{'arquivos_classicos':len(found_c),'buscas_GP':len(found_p),'familia_divisao_auditadas':nmodel,'tentativas_auditadas':nattempt,'candidatas_auditadas':ncandidate},
            'selecoes_diagnostico':selection_stats,
            'limites':['Nenhuma busca ou ajuste foi executado; apenas arquivos arquivados foram verificados.',
                       'Dois filtros reutilizam as mesmas buscas e tentativas; não são validações independentes.',
                       'Malha finita não prova validade contínua, ausência de polos ou adequação física.',
                       'Score original usado conforme repr/status registrado; Hall of Fame arquiva perda e complexidade, não autentica o score por si só.',
                       'Reconferência numérica não demonstra veracidade biológica, identificação ou generalização.',
                       'Verificação do código e dos registros não prova isoladamente a cronologia real de acesso ao alvo reservado.']}


if __name__ == '__main__':
    partial = '--parcial' in sys.argv[1:]
    try:
        report = audit(partial)
    except Exception as exc:
        report = {'status':'ERRO_AUDITORIA', 'erro':repr(exc), 'checks':checks, 'divergencias':issues}
    report['auditor_sha256'] = sha(Path(__file__))
    output = HERE/('relatorio_parcial.json' if partial else 'relatorio_final.json')
    output.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps({'status':report['status'],'checks':report.get('checks'), 'divergencias':len(report.get('divergencias',[])), 'contagens':report.get('contagens'), 'arquivo':str(output)},ensure_ascii=False))
    if report['status'] in ('FALHOU','ERRO_AUDITORIA'): sys.exit(1)
