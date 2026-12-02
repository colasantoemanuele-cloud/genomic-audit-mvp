import sys,traceback; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi")
from pilota import *
import anndata as ad
A=ad.read_h5ad("/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi/GSE131907_pilota.h5ad")
for t in ("T","Mieloidi","Epiteliali"):
    try: i,_=analizza(A,t,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi/GSE131907"); print(json.dumps(i,indent=1,default=str),flush=True)
    except Exception: print("FALLITO",t); traceback.print_exc()
