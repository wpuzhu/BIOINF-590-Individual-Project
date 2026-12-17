from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
urls={}
for i in ('11','12'):
 for k,v in [('count_matrix','expr'),('cell_locations','location')]:
  urls[i+v]='drieslab/spatial-datasets/9398bd0/data/2016_ST_olfactory_bulb/'+k+'/Rep'+i+'_MOB_0_'+v+'.txt'
for i in ('A1','B1','C1','D1'):
 for k,v in [('ST-cnts','.tsv.gz'),('ST-spotfiles','_selection.tsv'),('ST-pat/lbl','_labeled_coordinates.tsv')]:
  urls[i+v]='almaan/her2st/85df741/data/'+k+'/'+i+v
def get(item):
 name,path=item
 for host in ['raw.githubusercontent.com/','media.githubusercontent.com/media/']:
  if subprocess.call(['curl','-fLs','--retry','2','https://'+host+path,'-o',name])==0 and not Path(name).read_bytes().startswith(b'version https://git-lfs'):return
 raise ValueError(name)
list(ThreadPoolExecutor(6).map(get,urls.items()))
