"""Conservation, symmetry and convergence checks for EV-07I."""
from pathlib import Path
import sys
import types
import unittest
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'viz'))
import ev07i as i
from ev02_field import panels
from ev07f import azimuth

def mock_cap(n=32,k=24):
    rn,zn=panels(n);dr=np.diff(rn);dz=np.diff(zn);ds=np.hypot(dr,dz)
    s=types.SimpleNamespace(area=2*np.pi*(rn[:-1]+rn[1:])/2*ds,
                            nr=-dz/ds,nz=dr/ds)
    return types.SimpleNamespace(n=n,k=k,rn=rn,zn=zn,s=s)

class TestEV07I(unittest.TestCase):
    def setUp(self):
        self.m=mock_cap()
        n,k=self.m.n,self.m.k
        s=(np.arange(n)+.5)/n
        self.cur=np.zeros((4*n,k))
        self.cur[:n]=np.exp(-((s[:,None]-.18)/.12)**2)*(1+.6*np.cos(2*azimuth(k)))
        self.phi=np.full((4*n,k),i.MEAN)
        self.phi[:n]-=.1*np.cos(2*azimuth(k))[None,:]*np.sin(np.pi*s[:,None])

    def test_partition_coverage_and_adaptation(self):
        for g in (2,4,6,8,12,32):
            for adaptive in (False,True):
                e=i.partitions(self.cur[:32],self.m.s.area[:32],g,adaptive)
                self.assertEqual(len(e),g+1)
                self.assertEqual((e[0],e[-1]),(0,32))
                self.assertTrue(np.all(np.diff(e)>0))
        e=i.partitions(self.cur[:32],self.m.s.area[:32],6,True)
        self.assertLess(e[3],16)

    def test_current_conservation_and_moment(self):
        for method in i.METHODS:
            q=i.Quadrature(self.m,self.phi,self.cur,6,12,method,'pair')
            z=q.nodes(self.cur)
            self.assertAlmostEqual(z.flux.sum(),self.cur[:32].sum(),places=12)
            np.testing.assert_allclose(z.flux,q.flux(self.cur),atol=1e-12)
            self.assertAlmostEqual(z.s@z.flux,q.sc@self.cur[:32].sum(axis=1),places=11)
            np.testing.assert_allclose(np.linalg.norm(z.normals,axis=1),1.,atol=1e-12)
            np.testing.assert_allclose(np.linalg.norm(z.starts-z.surface,axis=1),i.LAUNCH,atol=1e-12)
            np.testing.assert_allclose(np.hypot(z.surface[:,0],z.surface[:,1]),np.interp(z.s,q.arc,q.rn),atol=1e-12)
            np.testing.assert_allclose(z.surface[:,2],np.interp(z.s,q.arc,q.zn),atol=1e-12)
            self.assertLess(abs(z.flux@z.surface[:,0]),1e-12)
            self.assertLess(abs(z.flux@z.surface[:,1]),1e-12)
            self.assertLess(i.moment(z.flux,z.angle,1),1e-12)
            # Partition is held fixed while source nodes respond to current.
            new=self.cur.copy();new[:32]*=np.linspace(.5,2.,32)[:,None]
            edges=q.edges.copy();other=q.nodes(new)
            np.testing.assert_array_equal(q.edges,edges)
            self.assertGreater(np.max(abs(other.s-z.s)),1e-4)
            self.assertAlmostEqual(other.flux.sum(),new[:32].sum(),places=12)

    def test_exact_per_cell_limit(self):
        m=self.m;c=self.cur
        q=i.Quadrature(m,self.phi,c,32,24,'weighted','pair')
        z=q.nodes(c)
        np.testing.assert_allclose(z.s,np.repeat(q.sc,24),atol=1e-12)
        np.testing.assert_allclose(z.angle,np.tile(azimuth(24),32),atol=1e-12)
        np.testing.assert_allclose(z.flux,c[:32].ravel(),atol=1e-12)
        np.testing.assert_allclose(z.origin,(i.MEAN-self.phi[:32]).ravel(),atol=1e-12)

    def test_angular_quadrature_ties(self):
        sh,delta=i.angular_shares(24,12)
        np.testing.assert_allclose(sh.sum(axis=1),1.,atol=1e-12)
        self.assertEqual(np.count_nonzero(sh[1]),2)
        np.testing.assert_allclose(np.sort(sh[1][sh[1]>0]),[.5,.5])
        self.assertAlmostEqual(float(np.sum(sh[1]*delta[1])),0.)
        # Angular moments use actual position rather than sector label.
        self.assertAlmostEqual(i.moment([1,1],[0,np.pi],1),0.)

    def test_bad_symmetry_rejected(self):
        q=i.Quadrature(self.m,self.phi,self.cur,4,12,'weighted','pair')
        c=self.cur.copy();c[3,1]*=2
        with self.assertRaises(i.BarrierDomain):q.nodes(c)

    def test_pilot_plan_and_previous_controls(self):
        self.assertEqual(len(i.plan('pilot')),12)
        self.assertTrue(i.plan('pilot')<=i.plan('full'))
        self.assertEqual(len(i.plan('full')),216)
        old=i.archive()
        self.assertEqual(len(old),6)
        self.assertTrue(all(i.valid(r) for r in old.values()))
        self.assertTrue(all(r['quadrature']==i.MIDPOINT for r in old.values()))
        self.assertEqual(len(i.compare(old)),4)

    def test_paired_gate_and_missing_data(self):
        sys.path.insert(0,str(ROOT/'scripts'))
        from ev07i_report import gate
        old=i.archive()
        m=(5,'pair','energy_resolved')
        keys=[(*m,'midpoint',g,32,12) for g in (2,4,6)]
        r=gate(old,m,'midpoint','groups',(2,4,6),keys)
        self.assertEqual(r['current_status'],'pass')
        self.assertEqual(r['charge_status'],'fail')
        self.assertEqual(r['optics_status'],'fail')
        self.assertEqual(r['status'],'fail')
        r=gate(old,m,'midpoint','groups',(4,6),keys[1:])
        self.assertEqual(r['status'],'pairwise_fail')
        r=gate(old,m,'weighted','groups',(2,4,6),[(*m,'weighted',g,32,12) for g in (2,4,6)])
        self.assertEqual(r['status'],'incomplete')
        self.assertEqual(r['resolved'],0)

    def test_archive_consistency(self):
        # The checked-in pilot and targeted refinement both carry their
        # achieved coverage and failure flags; tests must not demand a
        # physical convergence pass when the data refute it.
        import json
        from ev07h import read_rows,footprint
        where=ROOT/'experiments/ev07i'
        for p in (where,where/'refinement'):
            report=json.loads((p/'summary.json').read_text())
            rows={i.key(r):r for r in read_rows(p/'raw.csv')}
            new={k:r for k,r in rows.items() if k[3]!='midpoint'}
            self.assertEqual(len(new),report['attempted'])
            self.assertEqual(sum(i.valid(r) for r in new.values()),report['valid_new'])
            points={}
            for r in read_rows(p/'impacts.csv'):points.setdefault(i.key(r),[]).append(r)
            for k,r in new.items():
                if not i.valid(r):continue
                pp=points[k]
                self.assertEqual(len(pp),k[4]*k[6])
                f=footprint([[float(t['x_nm']),float(t['y_nm'])] for t in pp],
                            [float(t['flux_na']) for t in pp])
                for name,val in f.items():
                    self.assertAlmostEqual(val,float(r[name]),delta=1e-8*max(1.,abs(val)))
                charge=sum(float(t['flux_na'])*float(t['flight_fs']) for t in pp)*i.NA_FS_TO_ELECTRONS
                self.assertAlmostEqual(charge/float(r['charge_electrons']),1.,places=10)
                if k[6]==24:
                    # At all surface azimuth samples the angular partition
                    # has no compression; both Fourier moments are exact.
                    self.assertLess(float(r['flux_m1_error']),1e-10)
                    self.assertLess(float(r['flux_m2_error']),1e-10)
        combined={i.key(r):r for p in (where,where/'refinement') for r in read_rows(p/'raw.csv')}
        accepted=read_rows(where/'acceptance.csv')
        self.assertEqual(len(accepted),12)
        sys.path.insert(0,str(ROOT/'scripts'))
        from ev07i_report import gate
        for r in accepted:
            m=(int(r['gap_nm']),r['case'],r['law']);method=r['quadrature']
            levels=tuple(map(int,r['levels'].split(';')))
            if r['study']=='mesh':ks=[(*m,method,8,n,12) for n in levels]
            elif r['study']=='angular_groups':ks=[(*m,method,8,32,a) for a in levels]
            else:ks=[(*m,method,g,32,12) for g in levels]
            actual=gate(combined,m,method,r['study'],levels,ks)
            for k in ('status','current_status','charge_status','optics_status'):
                self.assertEqual(actual[k],r[k])

if __name__=='__main__':unittest.main()
