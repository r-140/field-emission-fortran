"""Opt-in native evaluator; the original NumPy/SciPy implementation is default."""
import ctypes
import os
from pathlib import Path
import subprocess

import numpy as np


def build(path):
    src=Path(__file__).resolve().parent/'native/ring_field.c'
    path=Path(path).resolve()
    path.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run([os.environ.get('CC','cc'),'-O3','-std=c99','-shared','-fPIC',
                    str(src),'-lm','-o',str(path)],check=True)
    return path


class NativeRing:
    def __init__(self,path):
        self.lib=ctypes.CDLL(str(Path(path).resolve()))
        array=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        self.call=self.lib.ring_evaluate
        self.call.argtypes=[ctypes.c_size_t,ctypes.c_size_t,ctypes.c_double,ctypes.c_double]+[array]*6+[ctypes.c_int,array]
        self.call.restype=None

    def evaluate(self,gap,v,r,z,sr,sz,soft,weight,derivative):
        a,b,c,d,e,w=[np.ascontiguousarray(x,dtype=np.float64).ravel() for x in (r,z,sr,sz,soft,weight)]
        if len(a)!=len(b) or not len(c)==len(d)==len(e)==len(w):
            raise ValueError('Mismatched ring field arrays')
        out=np.empty((len(a),3),dtype=np.float64)
        self.call(len(a),len(c),gap,v,a,b,c,d,e,w,int(derivative),out)
        return (out[:,0],out[:,1:]) if derivative else out[:,0]


if __name__=='__main__':
    import sys
    print(build(sys.argv[1] if len(sys.argv)>1 else 'build/ev06d-native.so'))
