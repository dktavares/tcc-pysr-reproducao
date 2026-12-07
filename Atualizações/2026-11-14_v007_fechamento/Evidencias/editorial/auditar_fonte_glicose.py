"""Independent read-only source/extract audit; no kinetic-model fitting."""
from pathlib import Path
from zipfile import ZipFile
from lxml import etree
from hashlib import md5, sha256
from statistics import mean, stdev
from math import log
import json

BASE = Path(__file__).resolve().parent.parent
SOURCE = Path(r"<CAMINHO_LOCAL_OMITIDO>")
EXTRACT = BASE / "comparacao" / "novo_teste" / "dados_conferidos.json"
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}

def run():
    data = SOURCE.read_bytes()
    assert md5(data).hexdigest() == "730070991a92f377f59ba75d89726342"
    with ZipFile(SOURCE) as z:
        strings = ["".join(si.itertext()) for si in etree.fromstring(z.read("xl/sharedStrings.xml"))]
        tree = etree.fromstring(z.read("xl/worksheets/sheet6.xml"))
        cells = {c.get("r"): c for c in tree.xpath("//s:sheetData/s:row/s:c", namespaces=NS)}
        def value(address):
            cell = cells.get(address)
            if cell is None:
                return None
            v = cell.find("s:v", NS)
            if v is None:
                return None
            return strings[int(v.text)] if cell.get("t") == "s" else float(v.text)
        extracted = json.loads(EXTRACT.read_text(encoding="utf-8"))
        by_key = {(p["strain"], p["S0_g_L"]): p for p in extracted["points"]}
        checks = []
        for strain, columns, avgcol, sdcol in [
            ("EM42", "FGHI", "D", "E"),
            ("EM42_deltaDelta", "NOPQ", "H", "I"),
        ]:
            for row in [145, 146, 147, 148, 149, 151]:
                concentration = value(f"A{row}")
                original = [value(f"{c}{row}") for c in columns]
                p = by_key[(strain, concentration)]
                assert original == p["mu_replicates_h_1"]
                assert p["source_cells"] == [f"{c}{row}" for c in columns]
                assert p["n"] == 4
                m, sd = mean(original), stdev(original)
                assert abs(m - p["mu_mean_h_1"]) < 1e-12
                assert abs(sd - p["mu_sd_h_1"]) < 1e-12
                summary_row = row + 11
                assert abs(m - value(f"{avgcol}{summary_row}")) < 1e-12
                assert abs(sd - value(f"{sdcol}{summary_row}")) < 1e-12
                checks.append({
                    "strain": strain, "S0_g_L": concentration,
                    "mean_h_1": m, "sample_SD_h_1": sd,
                    "replicate_max_difference": max(abs(a-b) for a,b in zip(original,p["mu_replicates_h_1"])),
                    "extract_mean_difference": abs(m-p["mu_mean_h_1"]),
                    "extract_sd_difference": abs(sd-p["mu_sd_h_1"]),
                    "source_cached_mean_difference": abs(m-value(f"{avgcol}{summary_row}")),
                    "source_cached_sd_difference": abs(sd-value(f"{sdcol}{summary_row}")),
                })
        assert len(by_key) == 12
        assert all(value(f"{c}150") is None for c in "FGHINOPQ")
        assert all(value(f"{c}161") == "-" for c in "DEHI")
        t = [value(f"{c}3") for c in ["CO","CP","CQ","CR","CS","CT"]]
        assert all(b > a for a,b in zip(t,t[1:]))
        examples = []
        for rawrow, formularow, outcol, tabcol in [(5,4,"CO","B"),(6,5,"CP","C"),(7,6,"CQ","D"),(8,7,"CR","E")]:
            selected = [value(f"{c}{formularow}") for c in ["CO","CP","CQ","CR","CS","CT"]]
            assert selected == [value(f"{c}{rawrow}") for c in ["N","O","P","Q","R","S"]]
            y = [log(x) for x in selected]
            mt, my = mean(t), mean(y)
            slope = sum((a-mt)*(b-my) for a,b in zip(t,y)) / sum((a-mt)**2 for a in t)
            cached = value(f"{outcol}13")
            assert abs(slope-cached) < 1e-12
            examples.append({"formula_cell":f"{outcol}13", "recomputed_slope_h_1":slope,
                             "cached_difference":abs(slope-cached), "rounded_table_mu_h_1":value(f"{tabcol}145")})
        return {
            "status": "passed_source_and_extract_checks",
            "source_md5": md5(data).hexdigest(), "source_sha256": sha256(data).hexdigest(),
            "extract_sha256": sha256(EXTRACT.read_bytes()).hexdigest(),
            "sheet": "Supp. Fig. S2", "distinct_concentrations_per_strain":6,
            "strains":2, "replicate_estimates":48, "points":checks,
            "authors_example_Ecoli_0_1g_L_only":examples,
            "no_new_growth_windows_selected":True,
            "no_kinetic_model_error_computed":True,
            "scope":"Audits published growth-rate estimates and one authors example, not all OD-to-mu reconstructions.",
        }

if __name__ == "__main__":
    result = run()
    output = Path(__file__).with_name("AUDITORIA_FONTE_GLICOSE.json")
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"status":result["status"], "points":len(result["points"]),
                      "replicate_estimates":result["replicate_estimates"], "output":str(output)},ensure_ascii=False))
