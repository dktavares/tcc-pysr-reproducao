"""New registered table and physical-search ablation; never changes prior runs."""
from __future__ import annotations
import os
os.environ.setdefault("JULIA_PKG_OFFLINE", "true")
os.environ.setdefault("JULIA_NUM_THREADS", "1")
os.environ.setdefault("PYTHONIOENCODING", "utf-8")
import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import sympy as sp

B = Path(__file__).resolve().parent
R = B / "resultados"
FROZEN = B / "codigo_base/validar_modelos_congelado.py"
PROTOCOL = B / "PROTOCOLO_ANTES_DOS_TESTES.md"
DATA = B / "fontes/rhodococcus_ukmp5m_suhaila2013.json"
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(FROZEN) == "8a9b6fb1af10e12bfac241040e49aca4293663ff38e49024a8163ff9d4275af2"
spec = importlib.util.spec_from_file_location("frozen_for_meeting", FROZEN)
base = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = base
spec.loader.exec_module(base)


def clean(x):
    if isinstance(x, dict): return {str(k): clean(v) for k,v in x.items()}
    if isinstance(x, (list,tuple,np.ndarray)): return [clean(v) for v in x]
    if isinstance(x, np.bool_): return bool(x)
    if isinstance(x, np.integer): return int(x)
    if isinstance(x, (float,np.floating)): return float(x) if math.isfinite(x) else None
    return x


def save(path, value):
    path.parent.mkdir(exist_ok=True, parents=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(clean(value),ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    temporary.replace(path)


def cases():
    out=[]
    source=json.loads(DATA.read_text(encoding="utf-8"))
    idx=source["fit_indices"]
    x=np.array(source["S_mg_L"],float)[idx]
    y=np.array(source["mu_h_1"],float)[idx]
    for i in range(len(x)):
        out.append({"id":f"rhodococcus_loo_{i+1:02}","article":"Suhaila2013",
                    "S":x.tolist(),"y":y.tolist(),"test":[j==i for j in range(len(x))],
                    "new_article":True})
    return out


def physical_grid(x):
    xmax=1.05*float(np.max(x))
    grid=np.unique(np.r_[np.linspace(0,xmax,65),np.geomspace(max(xmax*1e-9,1e-9),xmax,65)])
    assert len(grid)==129
    return grid


SCREEN_JULIA = """
function tcc_admissible_mu(mu, cap)
    return all(isfinite, mu) && minimum(mu) >= -1.0e-8 && maximum(mu) <= cap
end
"""


def loss_code(x,y):
    grid=physical_grid(x)
    cap=max(2.0*float(max(y)),float(max(y))+.05)
    literal=" ".join(format(float(z),".17g") for z in grid)
    return f"""
function tcc_bio_loss(tree, dataset::Dataset{{T,L}}, options)::L where {{T,L}}
    prediction, flag = eval_tree_array(tree, dataset.X, options)
    if !flag || !all(isfinite, prediction)
        return L(Inf)
    end
    grid = T[{literal}]
    g, valid = eval_tree_array(tree, grid, options)
    if !valid
        return L(Inf)
    end
    mu = vec(grid) .* g
    if !Main.tcc_admissible_mu(mu, T({cap:.17g}))
        return L(Inf)
    end
    value = sum(dataset.weights .* (prediction .- dataset.y).^2) / sum(dataset.weights)
    return isfinite(value) ? L(value) : L(Inf)
end
"""


def evaluate_candidates(frame,x,y):
    grid=base.grade_diagnostico(1.05*float(max(x)))
    cap=max(2.0*float(max(y)),float(max(y))+.05)
    variable=sp.Symbol("x0")
    ok,reasons,poles=[],[],[]
    for _,row in frame.iterrows():
        try:
            with np.errstate(all="ignore"):
                values=np.asarray(row["lambda_format"](grid.reshape(-1,1)),float).reshape(-1)
                if values.size==1: values=np.full_like(grid,float(values[0]))
                mu=grid*values
            finite=mu.shape==grid.shape and bool(np.isfinite(mu).all())
            roots=base.polos_reais_no_intervalo(variable*row["sympy_format"],variable,1.05*float(max(x)))
            accepted=finite and float(np.min(mu))>=-1e-8 and float(np.max(mu))<=cap and not roots
            reason="ok" if accepted else ("polo_real_no_intervalo" if roots else "nao_finita_negativa_ou_pico_extremo")
        except Exception:
            accepted=False;reason="erro_ao_avaliar_grade";roots=[math.nan]
        ok.append(bool(accepted));reasons.append(reason)
        poles.append(";".join("indeterminado" if not math.isfinite(p) else f"{p:.12g}" for p in roots))
    frame=frame.copy()
    frame["fisicamente_admissivel"]=ok
    frame["triagem_fisica"]=reasons
    frame["polos_reais_intervalo"]=poles
    return frame


def diagnose(predictor,x,y):
    grid=base.grade_diagnostico(1.05*float(max(x)))
    with np.errstate(all="ignore"):
        pred=np.asarray(predictor(grid),float)
    if pred.ndim==0: pred=np.full_like(grid,float(pred))
    finite=bool(np.isfinite(pred).all())
    cap=max(2.0*float(max(y)),float(max(y))+.05)
    return {"domain_mg_L":[0,1.05*float(max(x))],"amplitude_cap_h_1":cap,
            "finite":finite,"min":float(np.min(pred)) if finite else None,
            "max":float(np.max(pred)) if finite else None,
            "peak_S":float(grid[int(np.argmax(pred))]) if finite else None,
            "nonnegative":finite and bool(np.min(pred)>=-1e-8),
            "amplitude_ok":finite and bool(np.max(pred)<=cap)}


def search(case,seed,physical,smoke=False):
    from pysr import PySRRegressor
    from pysr.julia_import import jl
    jl.seval(SCREEN_JULIA)
    S=np.asarray(case["S"],float);y=np.asarray(case["y"],float);test=np.array(case["test"],bool)
    xtrain,ytrain=S[~test],y[~test]
    variant="restricao_na_busca" if physical else "triagem_posterior"
    folder=(B/"testes_tecnicos" if smoke else R)/case["id"]/variant
    options=dict(niterations=1 if smoke else 80,populations=2 if smoke else 25,
                 binary_operators=["+","-","*","/"],unary_operators=["square"],
                 maxsize=20,progress=False,deterministic=True,parallelism="serial",random_state=seed,
                 model_selection="best",output_directory=str(folder/"pysr_runs"))
    if physical: options["loss_function"]=loss_code(xtrain,ytrain)
    model=PySRRegressor(**options)
    weights=(xtrain/max(xtrain))**2
    model.fit(xtrain.reshape(-1,1),ytrain/xtrain,weights=weights)
    frame=evaluate_candidates(model.equations_,xtrain,ytrain)
    admissible=frame.loc[frame.fisicamente_admissivel].copy()
    if admissible.empty:
        frame.drop(columns=["lambda_format"],errors="ignore").to_csv(folder/f"candidatas_{seed}.csv",index=False)
        raise RuntimeError("Nenhuma candidata admissivel na triagem final.")
    eligible=admissible.loc[admissible.loss<=1.5*float(admissible.loss.min())]
    selected=eligible.score.astype(float).idxmax()
    row=frame.loc[selected]
    fn=row["lambda_format"]
    def predictor(x):
        values=np.asarray(x,float).reshape(-1)
        with np.errstate(all="ignore"):
            g=np.asarray(fn(values.reshape(-1,1)),float).reshape(-1)
            if g.size==1: g=np.full_like(values,float(g[0]))
            return values*g
    pred=predictor(S)
    if not np.isfinite(pred).all(): raise RuntimeError("Previsao nao finita em observacao reservada.")
    equation="S*("+str(row["sympy_format"]).replace("x0","S")+")"
    actual_loss=float(np.sum(weights*(predictor(xtrain)/xtrain-ytrain/xtrain)**2)/weights.sum())
    frame["selected"]=frame.index==selected
    frame.drop(columns=["lambda_format"],errors="ignore").to_csv(folder/f"candidatas_{seed}.csv",index=False)
    return {"failed":False,"case":case["id"],"seed":seed,"variant":variant,
            "equation":equation,"predictions":pred,"S":S,"observed":y,"test":test,
            "train":base.metricas(y[~test],pred[~test]),"evaluation":base.metricas(y[test],pred[test]),
            "reported_training_loss":float(row["loss"]),"recomputed_training_loss":actual_loss,
            "complexity_g":int(row["complexity"]),"score":float(row["score"]),
            "admissible_candidates":len(admissible),"total_candidates":len(frame),
            "diagnostic":diagnose(predictor,xtrain,ytrain),
            "reserved_extrapolates":bool(np.any(S[test]<min(xtrain)) or np.any(S[test]>max(xtrain)))}


def classical(case):
    S=np.array(case["S"],float);y=np.array(case["y"],float);test=np.array(case["test"],bool)
    records=[]
    for model in base.MODELOS:
        try:
            p,sse=base.ajustar_modelo(model,S[~test],y[~test],seed=42,n_chutes_aleatorios=35)
            pred=model.funcao(S,*p)
            diag=diagnose(lambda z:model.funcao(z,*p),S[~test],y[~test])
            records.append({"model":model.nome,"failed":False,"parameters":base.parametros_publicaveis(model,p),
                            "parameters_internal":p,"predictions":pred,"train":base.metricas(y[~test],pred[~test]),
                            "evaluation":base.metricas(y[test],pred[test]),"diagnostic":diag,
                            "parameter_boundary":base.parametros_no_limite(model,p,S[~test],y[~test]),
                            "starts":36,"SSE_train":sse})
        except Exception as exc:
            records.append({"model":model.nome,"failed":True,"error":repr(exc)})
    return {"case":case,"models":records}


def smoke_test():
    from pysr.julia_import import jl
    jl.seval(SCREEN_JULIA)
    checks={"positive":bool(jl.seval("tcc_admissible_mu(Float32[0,0.01,0.02], Float32(0.1))")),
            "negative_rejected":not bool(jl.seval("tcc_admissible_mu(Float32[0,-0.01], Float32(0.1))")),
            "cap_rejected":not bool(jl.seval("tcc_admissible_mu(Float32[0,0.2], Float32(0.1))")),
            "nonfinite_rejected":not bool(jl.seval("tcc_admissible_mu(Float32[0,Inf], Float32(0.1))"))}
    assert all(checks.values())
    record=search(cases()[0],42,True,smoke=True)
    tolerance=max(1e-12,abs(record["reported_training_loss"])*1e-4)
    checks["loss_matches"]=abs(record["reported_training_loss"]-record["recomputed_training_loss"])<=tolerance
    assert checks["loss_matches"]
    save(B/"testes_tecnicos/integracao.json",{"checks":checks,"not_a_scientific_run":True,"record":record})
    print("SMOKE_OK",json.dumps(checks),flush=True)


def run():
    smoke=json.loads((B/"testes_tecnicos/integracao.json").read_text(encoding="utf-8"))
    assert all(smoke["checks"].values())
    config={"started_utc":datetime.now(timezone.utc).isoformat(),"protocol_sha256":sha(PROTOCOL),
            "script_sha256":sha(__file__),"frozen_sha256":sha(FROZEN),"data_sha256":sha(DATA),
            "pdf_sha256":sha(B/"fontes/Suhaila_2013_Rhodococcus_UKMP5M.pdf") if (B/"fontes/Suhaila_2013_Rhodococcus_UKMP5M.pdf").is_file() else None,
            "versions":{p:importlib.metadata.version(p) for p in ["pysr","numpy","pandas","scipy","sympy"]},
            "cases":cases(),"expected_searches":36,"expected_classical_fits":30,
            "seeds":[42,43,44],"iterations":80,"populations":25,"maxsize_g":20}
    destination=R/"manifesto_antes_das_buscas.json"
    if destination.exists():
        old=json.loads(destination.read_text(encoding="utf-8"))
        for k in ["protocol_sha256","script_sha256","frozen_sha256","data_sha256","pdf_sha256"]:
            assert old[k]==config[k],f"Frozen input changed: {k}"
    else: save(destination,config)
    started=time.perf_counter();completed=failures=0
    for case in cases():
        path=R/case["id"]/"classicos.json"
        if not path.exists(): save(path,classical(case))
        for physical in (False,True):
            variant="restricao_na_busca" if physical else "triagem_posterior"
            for seed in (42,43,44):
                path=R/case["id"]/variant/f"semente_{seed}.json"
                if path.exists():
                    previous=json.loads(path.read_text(encoding="utf-8"));completed+=1
                    failures+=int(previous["failed"]);continue
                tick=time.perf_counter();print("START",case["id"],variant,seed,flush=True)
                try: result=search(case,seed,physical)
                except Exception as exc:
                    result={"failed":True,"case":case["id"],"seed":seed,"variant":variant,"error":repr(exc)}
                result.update(duration_seconds=time.perf_counter()-tick,protocol_sha256=sha(PROTOCOL))
                save(path,result);completed+=1;failures+=int(result["failed"])
                save(R/"progresso.json",{"completed":completed,"expected":36,"failures":failures,
                                       "last_case":case["id"],"last_variant":variant,"last_seed":seed,
                                       "elapsed_seconds":time.perf_counter()-started})
                print("DONE",completed,"/36",variant,seed,"failed",result["failed"],flush=True)
    save(R/"execucao_concluida.json",{"completed":completed,"expected":36,"failures":failures,
                                    "elapsed_seconds":time.perf_counter()-started,
                                    "ended_utc":datetime.now(timezone.utc).isoformat(),"protocol_sha256":sha(PROTOCOL)})
    print("COMPLETE",completed,"failures",failures,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--smoke",action="store_true")
    args=parser.parse_args()
    if args.smoke: smoke_test()
    else: run()
