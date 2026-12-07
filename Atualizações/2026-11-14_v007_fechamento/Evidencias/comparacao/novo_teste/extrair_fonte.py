import sys
"""Read-only OOXML extraction; preserves original workbook and validates authors' summaries."""
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import hashlib,json,statistics,math,csv,shutil

B=Path(__file__).resolve().parent
SOURCE=Path(sys.argv[1]) if len(sys.argv)>1 else B/'fonte_original.xlsx'
N={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
SHA=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    with ZipFile(SOURCE) as z:
        strings=[''.join(v.itertext()) for v in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        root=ET.fromstring(z.read('xl/worksheets/sheet6.xml'))
        cells={}
        for c in root.findall('s:sheetData/s:row/s:c',N):
            v=c.find('s:v',N)
            if v is not None:
                cells[c.attrib['r']]=strings[int(v.text)] if c.get('t')=='s' else v.text
    num=lambda a:float(cells[a])
    strains=[('EM42','P. putida EM42','FGHI','D','E'),
             ('EM42_deltaDelta','P. putida EM42 Δgcd ΔhexR','NOPQ','H','I')]
    points=[];checks=[]
    for code,label,cols,mc,dc in strains:
        for row in [145,146,147,148,149,151]:
            s=num(f'A{row}');refs=[f'{c}{row}' for c in cols]
            values=[num(a) for a in refs];mean=statistics.mean(values);sd=statistics.stdev(values)
            mr=f'{mc}{row+11}';sr=f'{dc}{row+11}'
            dm=abs(mean-num(mr));ds=abs(sd-num(sr))
            assert dm<1e-12 and ds<1e-12
            points.append(dict(strain=code,strain_label=label,S0_g_L=s,
                mu_replicates_h_1=values,mu_mean_h_1=mean,mu_sd_h_1=sd,n=4,
                source_cells=refs,source_mean_cell=mr,source_sd_cell=sr))
            checks.append(dict(strain=code,S0_g_L=s,mean_difference=dm,sd_difference=ds))
    # Authors illustrate their log-linear estimate for E. coli at 0.1 g/L.
    # This independently checks that the table's unit is a time-logarithmic slope;
    # it does not reconstruct undocumented fitting windows for all other cultures.
    cols=['CO','CP','CQ','CR','CS','CT'];times=[num(c+'3') for c in cols]
    tmean=statistics.mean(times);den=sum((t-tmean)**2 for t in times);example=[]
    for rr,mu_cell,rounded_cell in [(4,'CO13','B145'),(5,'CP13','C145'),(6,'CQ13','D145'),(7,'CR13','E145')]:
        logs=[math.log(num(c+str(rr))) for c in cols];m=statistics.mean(logs)
        slope=sum((t-tmean)*(y-m) for t,y in zip(times,logs))/den
        assert abs(slope-num(mu_cell))<1e-12
        assert abs(slope-num(rounded_cell))<=0.0005
        example.append(dict(source_od_range=f'CO{rr}:CT{rr}',mu_formula_cell=mu_cell,
            recomputed_mu_h_1=slope,cached_mu_h_1=num(mu_cell),
            rounded_table_cell=rounded_cell,rounded_mu_h_1=num(rounded_cell)))
    result=dict(source_name=SOURCE.name,source_sha256=SHA(SOURCE),source_md5=hashlib.md5(SOURCE.read_bytes()).hexdigest(),
        doi='10.1111/1751-7915.70406',zenodo_doi='10.5281/zenodo.20346027',
        sheet='Supp. Fig. S2',sheet_xml='xl/worksheets/sheet6.xml',
        S_definition='initial glucose concentration, g/L',mu_definition='authors tabulated growth-rate estimates, h^-1',
        preparation='unweighted mean of four authors growth-rate estimates per concentration; sample SD ddof=1',
        limitations=['Mu values are authors rounded derived estimates, not original OD instrument readings.',
          'Workbook also contains OD time courses; only the explicitly illustrated E.coli fitting window was independently reproduced.',
          'No fitting windows were selected using kinetic-model errors.',
          'Six distinct concentrations per strain; four replicates do not become 24 independent substrate levels.'],
        points=points,checks=checks,example_log_fit=example)
    B.mkdir(parents=True,exist_ok=True)
    dest=B/'fonte_original.xlsx'
    if dest.exists():assert SHA(dest)==SHA(SOURCE)
    else:shutil.copyfile(SOURCE,dest)
    (B/'dados_conferidos.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    with (B/'dados_medias.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=['strain','S0_g_L','mu_mean_h_1','mu_sd_h_1','n','source_cells'])
        w.writeheader();w.writerows({k:(';'.join(p[k]) if k=='source_cells' else p[k]) for k in w.fieldnames} for p in points)
    print(json.dumps(dict(points=len(points),replicates=sum(p['n'] for p in points),
        max_mean_difference=max(c['mean_difference'] for c in checks),
        max_sd_difference=max(c['sd_difference'] for c in checks),source_sha256=SHA(SOURCE)),indent=2))

if __name__=='__main__':main()
