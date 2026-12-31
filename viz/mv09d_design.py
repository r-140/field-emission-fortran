"""Fixed MV-09D holdout and independent, probe-only transition brackets."""
from dataclasses import asdict
import math
from scipy.optimize import brentq

from mv08b import ROOT, BASE, LAWS
from mv08b2 import AdaptivePair
from mv08b5 import geometry
from mv08b6 import ASPECT, MATERIALS
from mv09a import Case, MARGIN, CurrentPair
from mv09b import Point, REFERENCE, CURVED, RESERVE, select_law

OUT=ROOT/'build/mv09d'
ARCHIVE=ROOT/'experiments/mv09d'
# Uniform polycrystalline work functions in eV, Michaelson (1977), Table III,
# https://doi.org/10.1063/1.323539. Other inputs are inherited from B.6.
PHI={**MATERIALS,'Cu':4.65,'Ni':5.15}
G_LIMIT=.05
RMS_LIMIT=.02
OFFSET=.0015  # ± change in log voltage about each decision boundary
LAWS_TESTED=(CURVED,REFERENCE)

# All model inputs, cases and acceptance tests are fixed before ER scoring.
HOLDOUT={
    't01':Point(3.2,13.,'W_Li',7.4),
    't02':Point(5.8,37.,'W_Li',8.8),
    't03':Point(3.8,28.,'W',8.2),
    't04':Point(5.2,17.,'W',7.6),
    't05':Point(3.3,36.,'Mo',8.7),
    't06':Point(5.7,14.,'Mo',7.3),
    't07':Point(3.6,18.,'Pt',11.4),
    't08':Point(5.4,32.,'Pt',8.6),
    't09':Point(3.4,26.,'Cu',7.75),
    't10':Point(5.6,24.,'Cu',8.65),
    't11':Point(3.7,16.,'Ni',8.45),
    't12':Point(5.3,34.,'Ni',7.55),
}
# (radius, gap, material, lower field, upper field, budget)
BRACKETS={'vacuum':(4.1,24.,'W',7.1,8.9,.05),
          'supply':(4.25,22.,'Pt',7.1,10.5,.10)}


class TrialCase(Case):
    def supported(self):
        return (self.metal in PHI and self.law in LAWS and 3<=self.radius_nm<=6
                and 10<=self.gap_nm<=40 and 7<=self.field_v_nm<=(12 if self.metal=='Pt' else 9))

    def eligible(self):
        return self.supported()


class TrialPoint(Point):
    # Restricted to this offline comparison. Never register the holdout
    # in the production lists used by MV-09A/B/C.
    def eligible(self):
        return self.case(REFERENCE).supported()

    def case(self,law):
        return TrialCase(**asdict(self),law=law)


class TrialPair(CurrentPair):
    def __init__(self,r,d,metal,controls):
        self.phi=PHI[metal]
        self.controls=controls
        AdaptivePair.__init__(self,d,controls,geometry=geometry(r,ASPECT))


def boundary(name):
    r,d,metal,lo,hi,tol=BRACKETS[name]
    model=TrialPair(r,d,metal,BASE)
    seen={}
    def score(f):
        f=float(f)
        if f not in seen:
            if name=='vacuum':
                v=f/model.s.field[0]
                probe=model.first_update(REFERENCE,v)
                value=probe['probe_laplace_na']/probe['probe_current_na']-1+MARGIN
            else:
                _,_,estimate=select_law(model,TrialPoint(r,d,metal,f),'auto',tol)
                value=estimate+RESERVE
            seen[f]=float(value)-tol
        return seen[f]
    root=brentq(score,lo,hi,xtol=1e-8)
    if not score(root*math.exp(-OFFSET))<0<score(root*math.exp(OFFSET)):
        raise ValueError('missing probe bracket')
    return [dict(boundary=name,field_v_nm=f,score_minus_limit=y,is_root=f==root)
            for f,y in sorted(seen.items())]


def design(trials):
    points=HOLDOUT.copy()
    for name,(r,d,m,lo,hi,tol) in BRACKETS.items():
        subset=[x for x in trials if x['boundary']==name]
        roots=[x for x in subset if str(x['is_root'])=='True']
        if len(roots)!=1 or not abs(float(roots[0]['score_minus_limit']))<=1e-7:
            raise ValueError('invalid boundary')
        f=float(roots[0]['field_v_nm'])
        if not lo<f<hi:
            raise ValueError('root outside interval')
        for side,suffix in [(-1,'low'),(1,'high')]:
            target=f*math.exp(side*OFFSET)
            pair=[x for x in subset if abs(float(x['field_v_nm'])-target)<1e-8]
            if len(pair)!=1 or not 0<side*float(pair[0]['score_minus_limit'])<math.inf:
                raise ValueError('missing signed control')
            points[name+'_'+suffix]=Point(r,d,m,target)
    return points
