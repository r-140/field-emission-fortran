"""Native Fourier potential and influence matrices for the EV-07G integrator."""
import ctypes
import os
from pathlib import Path
import subprocess
import numpy as np

def build(path):
    path=Path(path).resolve();path.parent.mkdir(parents=True,exist_ok=True)
    src=Path(__file__).resolve().parent/'native/poisson_fourier.c'
    subprocess.run([os.environ.get('CC','cc'),'-O3','-std=c99','-shared','-fPIC',
                    str(src),'-lm','-o',str(path)],check=True)
    return path

def arr(a):
    return np.ascontiguousarray(a,dtype=np.float64).ravel()

class Native:
    def __init__(self,path):
        self.lib=ctypes.CDLL(str(Path(path).resolve()))
        a=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        self.sum=self.lib.sum_modes
        self.sum.argtypes=[ctypes.c_size_t,ctypes.c_size_t,ctypes.c_int,ctypes.c_int,ctypes.c_double]+[a]*8
        self.sum.restype=None
        self.influence=self.lib.surface_modes
        self.influence.argtypes=[ctypes.c_size_t,ctypes.c_size_t,ctypes.c_size_t,ctypes.c_int,ctypes.c_int,ctypes.c_double]+[a]*8
        self.influence.restype=None

    def evaluate(self,gap,r,z,sr,sz,soft,w,grad=False):
        r,z,sr,sz,soft=[arr(x) for x in (r,z,sr,sz,soft)]
        w=np.asarray(w)
        if w.ndim!=2 or len(w)>13 or w.shape[1]!=len(sr) or len(r)!=len(z) or not len(sr)==len(sz)==len(soft):
            raise ValueError('incompatible Fourier sources')
        out=np.empty((len(r),len(w),3,2))
        self.sum(len(r),len(sr),len(w)-1,int(grad),gap,r,z,sr,sz,soft,arr(w.real),arr(w.imag),out)
        return out[...,0]+1j*out[...,1]

    def surface(self,gap,r,z,sr,sz,w,order,mmax,normals=None):
        r,z,sr,sz,w=[arr(x) for x in (r,z,sr,sz,w)]
        if len(sr)%order or mmax>12:raise ValueError('invalid native surface resolution')
        nr,nz=[arr(x) for x in normals] if normals is not None else (np.zeros_like(r),np.zeros_like(r))
        out=np.empty((mmax+1,len(r),len(sr)//order))
        self.influence(len(r),len(sr)//order,order,mmax,int(normals is not None),gap,r,z,nr,nz,sr,sz,w,out)
        return out
