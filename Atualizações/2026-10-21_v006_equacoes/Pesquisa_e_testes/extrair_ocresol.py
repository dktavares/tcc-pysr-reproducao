from pathlib import Path
from io import BytesIO
import json
import fitz
import numpy as np
from PIL import Image
from scipy.ndimage import label

B=Path(__file__).resolve().parent
pdf=fitz.open(B/'fontes/Kaymaz_2012_ocresol.pdf')
page=pdf[5]
entry=max(page.get_images(),key=lambda p:p[2]*p[3])
data=pdf.extract_image(entry[0])
image=Image.open(BytesIO(data['image'])).convert('RGB')
assert image.size==(521,299)
(B/'fontes/Kaymaz_Figura5_imagem_original.png').write_bytes(data['image'])
a=np.asarray(image).astype(float)
mask=(a[:,:,0]>170)&(a[:,:,1]>60)&(a[:,:,1]<195)&(a[:,:,2]<160)&(a[:,:,0]>1.2*a[:,:,1])&(a[:,:,1]>1.1*a[:,:,2])
objects,n=label(mask)
centres=[]
for i in range(1,n+1):
    yy,xx=np.where(objects==i)
    if len(xx)>=8:centres.append({'x_pixel':float(xx.mean()),'y_pixel':float(yy.mean()),'pixels':len(xx)})
assert len(centres)==6,centres
centres.sort(key=lambda c:c['x_pixel'])
print(json.dumps({'width':521,'height':299,'centres':centres},indent=2))
# Calibration points read on the original embedded plot, not on a rescaled page.
x0,x600,y0,y03=57.,505.,249.,9.
points=[]
for c in centres:
    points.append({**c,'S0_mg_L':(c['x_pixel']-x0)*600/(x600-x0),
                   'mu_h_1':(y0-c['y_pixel'])*.3/(y0-y03)})
result={'source':'Kaymaz et al. 2012','doi':'10.2225/vol15-issue1-fulltext-4',
        'url':'https://www.scielo.cl/pdf/ejb/v15n1/a03.pdf','pdf_page':6,'figure':5,
        'organism':'Pseudomonas putida DSM 548 (pJP4)','substrate':'o-cresol',
        'measurement':'growth rates estimated by authors from exponential growth phases',
        'S_type':'initial concentration S0','origin':'calibrated raster-marker extraction',
        'calibration':{'x0_pixel':x0,'x600_pixel':x600,'y0_pixel':y0,'y0_3_pixel':y03},
        'horizontal_scale_mg_L_per_pixel':600/(x600-x0),
        'vertical_scale_h_1_per_pixel':.3/(y0-y03),
        'three_pixel_vertical_scale_h_1':3*.3/(y0-y03),
        'uncertainty_note':'pixel scale is not experimental standard deviation',
        'replicate_count':None,'sd_mu_h_1':None,'points':points,
        'published_Haldane':{'mu_m_h_1':.519,'Ks_mg_L':223.84,'Ki_mg_L':130.883}}
(B/'fontes/ocresol_kaymaz2012.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print('DIGITIZED',json.dumps(points,indent=2))
