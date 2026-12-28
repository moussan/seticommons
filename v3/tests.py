from pathlib import Path
import unittest,math
from summarize import *
class Tests(unittest.TestCase):
    def test_selection(self):
        plan=read('plan');self.assertEqual(len(plan),39)
        self.assertEqual(sum(r['type']=='planet' for r in plan),13)
        self.assertFalse(set(r['kic'] for r in plan)&set(Path('exclude.txt').read_text().split()))
        self.assertEqual([r['kic'] for r in plan+read('extra')],[r['kic'] for r in read('manifest')])
        self.assertEqual(sum(r['status']=='missing' for r in read('manifest')),3)
    def test_pairing(self):
        rows=read('pairs')
        period={r['kic']:float(r['period']) for r in read('plan')+read('extra')}
        for r in rows:
            self.assertLessEqual(abs(float(r['off'])-float(r['t'])-period[r['kic']]/2),.02043365/2+1e-8)
            self.assertEqual(num(r,'paired'),all(num(r,i) for i in ['near','off_near','core','off_core']))
            if num(r,'obs'):self.assertGreaterEqual(num(r,'low'),4)
        for star in read('stars'):
            rr=[r for r in rows if r['kic']==star['kic'] and (star['tier']=='scheduled' or num(r,'paired'))]
            self.assertEqual(len(rr),num(star,'n'))
            for field in ('obs','expected','negative','physical'):self.assertEqual(sums(rr,field),num(star,field))
    def test_results(self):
        a=[r for r in read("stars") if r["group"]=="additional" and r["tier"]=="eligible"]
        self.assertEqual([sums(a,k) for k in ("n","obs","expected","physical","negative")],[79,40,54,30,0])
        self.assertEqual([num(r,"with_overlap") for r in read("overlap")],[0,35,0])
        self.assertFalse(set(r["kic"] for r in read("extra")) & (set(Path("exclude.txt").read_text().split()) | set(r["kic"] for r in read("plan"))))
        s=[r for r in read('stars') if r['group']=='planet' and r['tier']=='eligible']
        self.assertEqual([sums(s,k) for k in ('n','obs','expected','negative')],[186,164,169,0])
        self.assertEqual(len({r['channel'] for r in s}),13)
        self.assertAlmostEqual(float(read('summary')[0]['delta']),mean((num(r,'obs')-num(r,'expected'))/num(r,'n') for r in s))
        self.assertEqual([int(r['extra']) for r in read('forecast_check')],[3387,3406])
        self.assertAlmostEqual(float(read('stress_check')[-1]['upper_aligned']),.1008707781)
if __name__=='__main__':unittest.main()
