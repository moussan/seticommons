from infer import *
import unittest
from pathlib import Path
class Checks(unittest.TestCase):
    def test_exact(self):
        for i,j in zip(dist([.3,.7],1),[.21,.58,.21]):self.assertAlmostEqual(i,j)
        self.assertAlmostEqual(upper([1]*20,0,.05),1-.05**.05)
        self.assertEqual(upper([0]*20,1),1)
        for y in [0,1,2,5]:
            q=[.1,.4,.8,.33,.2,.9];k=need(q,y)
            for d in [0,-1]:
                n=k+d
                p=dist(q+[sum(q)/len(q)]*n,.1)
                self.assertEqual(sum(p[:y+1])<=.04,d==0)
            for x,z in zip(cdf(q,.3,y),itertools.accumulate(dist(q,.3))):self.assertAlmostEqual(x,z)
        q=[.6]*60;u=upper(q,3,.04,.5)
        self.assertAlmostEqual(sum(a*b for a,b in zip([.125,.375,.375,.125],cdf(q,u,3))),.04)
    def test_protocol(self):
        rows=[r for r in read('cohort') if r['split']!='control']
        ids=[int(r['kic']) for r in rows]
        plan=[int(s.split()[0]) for s in Path('selection.txt').read_text().splitlines()]
        self.assertEqual(ids,plan[:len(ids)])
        self.assertEqual(len(set(plan)),288)
        self.assertFalse(set(plan)&set(map(int,Path('excluded-v1.txt').read_text().split())))
        self.assertFalse(any(i%499 in (11,13,17,19,23,29,31) for i in plan))
        n=sum(r['status']=='keep' for r in rows)
        self.assertTrue((n==160 and rows[-1]['status']=='keep') or (n<160 and len(rows)==288))
        self.assertEqual(n,len(read('observed'))-3)
        self.assertEqual({r['kic'] for r in read('flagged')},{r['kic'] for r in read('observed') if r['split']!='control' and int(r['dip_centers'])>0})
        self.assertEqual({r['status'] for r in read('controls')},{'invalid_pair','primary_short','diagnostic_long'})
    def test_correlation(self):
        for mode in ['transit','isotropic']:
            rows=[r for r in read('correlation') if r['orientation']==mode]
            self.assertTrue(all(float(a['exposure'])>=float(b['exposure']) for a,b in zip(rows,rows[1:])))
            for r,model in [(rows[0],'independent'),(rows[-1],'season')]:
                base=next(z for z in read('results') if key(z)==(.01,20,1) and z['model']==model and z['orientation']==mode)
                self.assertEqual(r['upper_safe'],base['upper_safe'])
        self.assertEqual(len(read('stability')),7200)
        self.assertTrue(all(0<=float(x['coverage'])<=1.000000001 for x in read('stability')))
    def test_stress(self):
        for r in read('stress'):
            base=next(z for z in read('results') if key(z)==(.01,20,float(r['scale'])) and z['model']==r['model'] and z['orientation']==r['orientation'])
            self.assertLessEqual(float(r['exposure']),float(base['exposure']))
            self.assertGreaterEqual(float(r['upper_safe']),float(base['upper_safe']))
    def test_model(self):
        table=read('results')
        self.assertEqual(len(table),48)
        for r in table:
            self.assertLessEqual(float(r['lower_exposure']),float(r['exposure']))
            self.assertLessEqual(float(r['upper_nominal']),float(r['upper_safe']))
            self.assertLessEqual(float(r['assumed_all_natural']),float(r['assumed_half_natural']))
            self.assertLessEqual(float(r['assumed_half_natural']),float(r['upper_safe']))
        for r in read('draws'):
            if int(r['period'])>=100:self.assertTrue(all(int(r['m'+str(i)])==0 for i in range(2,6)))
        for r in read('by_star'):
            self.assertAlmostEqual(float(r['joint']),float(r['recovery'])*float(r['geometry']),places=9)
        self.assertAlmostEqual(float(read('contrast')[0]['mean']),float(read('bootstrap')[2]['mean']),places=8)
        self.assertEqual([r['exposure'] for r in table if r['period']=='100' and r['model']=='season'],[r['exposure'] for r in table if r['period']=='100' and r['model']=='independent'])
if __name__=='__main__':unittest.main()
