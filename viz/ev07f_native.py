"""Optional native accelerator for EV-07F's modal potential, not another model."""
import ctypes
import os
from pathlib import Path
import subprocess
import numpy as np

def build(path):
    path=Path(path).resolve();path.parent.mkdir(parents=True,exist_ok=True)
    src=Path(__file__).resolve().parent/'native/fourier_field.c'
    subprocess.run([os.environ.get('CC','cc'),'-O3','-std=c99','-shared','-fPIC',
                    str(src),'-lm','-o',str(path)],check=True)
    return path

class NativeFourier:
    def __init__(self,path,gap,sr,sz,w):
        self.lib=ctypes.CDLL(str(Path(path).resolve()))
        array=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        self.call=self.lib.fourier_modes
        self.call.argtypes=[ctypes.c_size_t,ctypes.c_size_t,ctypes.c_int,ctypes.c_double]+[array]*7
        self.call.restype=None
        w=np.asarray(w)
        if w.ndim!=2 or len(w)>7 or w.shape[1]!=len(sr) or len(sr)!=len(sz):
            raise ValueError('invalid modal weights')
        self.gap=gap;self.mmax=len(w)-1
        self.sr,self.sz,self.wr,self.wi=[np.ascontiguousarray(a,dtype=np.float64) for a in (sr,sz,w.real,w.imag)]
    def modes(self,r,z):
        r,z=np.broadcast_arrays(r,z)
        r,z=[np.ascontiguousarray(a,dtype=np.float64).ravel() for a in (r,z)]
        out=np.empty((len(r),self.mmax+1,2))
        self.call(len(r),len(self.sr),self.mmax,self.gap,r,z,self.sr,self.sz,self.wr,self.wi,out)
        return out[...,0]+1j*out[...,1]
