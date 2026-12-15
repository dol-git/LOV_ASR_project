"""GENESIS tagged binary restart reader adapted from established WT preparation tools."""
from pathlib import Path
import struct,numpy as np

def read_restart(path):
 b=Path(path).read_bytes();assert b[:8]==b'GD150608','Unsupported restart signature';pos=8;out={}
 while pos<len(b):
  assert len(b)-pos>=57,'Truncated restart';n=struct.unpack_from('<q',b,pos)[0];assert n>=57 and pos+n<=len(b),'Truncated restart block';kind=chr(b[pos+8]);name=b[pos+9:pos+49].decode().strip();assert name not in out;assert struct.unpack_from('<q',b,pos+n-8)[0]==0,'Unsupported split restart';out[name]=np.frombuffer(b[pos+49:pos+n-8],dtype={'i':'<i4','w':'<f8','d':'<f8','s':'<f4','b':'u1','l':'u1'}[kind]).copy();pos+=n
 n=int(out['num_atoms'][0]);x=np.column_stack([out['coord_'+a] for a in 'xyz']);box=np.array([out['box_size_'+a][0] for a in 'xyz']);assert x.shape==(n,3) and np.isfinite(x).all() and np.isfinite(box).all() and min(box)>0
 if int(out['rstfile_type'][0])==2:
  v=np.column_stack([out['velocity_'+a] for a in 'xyz']);assert v.shape==x.shape and np.isfinite(v).all()
 return x,box,out
