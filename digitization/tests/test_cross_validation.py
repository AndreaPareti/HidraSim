"""Test the attenuation comparison with synthetic ROOT files and known yields.
Check the numerical report, plots and handling of mismatched detector data.
"""
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

REPO=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(REPO))
import cross_validate_attenuation as cross
sys.path.pop(0)


def metadata():
    return dict(run_id=7,readout=dict(step_seed=12345,scin_pe_per_MeV=20.,cher_pe_per_photon=.5),
                signal_helper_defaults=dict(scin_attenuation_length_mm=1234.,cher_attenuation_length_mm=2345.),
                geometry=dict(n_modules_x=3,n_modules_y=1,active_modules=3,fibers_columns=2,fibers_rows=4,
                              tube_radius_mm=1.,packing_factor=1.733,module_length_mm=2500.,rotated_modules=False,
                              module_map=[0,1,2],sipm_modules=[2,0]),
                binning=dict(distance_start_mm=0.,distance_bin_width_mm=10.,distance_bins=250,time_bins=1000))


class CrossValidationConfigurationTests(unittest.TestCase):
    def test_metadata_and_same_second_artifacts(self):
        with tempfile.TemporaryDirectory() as temporary:
            base=Path(temporary);source=base/'input.root';source.touch()
            snapshot=source.with_suffix('.metadata.json');value=metadata()
            snapshot.write_text(json.dumps(value))
            result,_=cross.metadata_for(source,None,{})
            self.assertEqual(result,value)
            for bad in (None,0,-1,float('inf'),True):
                value['signal_helper_defaults']['scin_attenuation_length_mm']=bad
                snapshot.write_text(json.dumps(value))
                with self.assertRaisesRegex(ValueError,'scin_attenuation_length_mm'):
                    cross.metadata_for(source,None,{})
            with patch.object(cross.pipeline,'processing_timestamp',return_value='2026-12-02_15-30-45'):
                for suffix in ('','_2026-12-02_15-30-45','_2026-12-02_15-30-45_2'):
                    paths=cross.reserve_outputs(source,base/'results',{'run_id':7})
                    self.assertEqual(paths['label'],'cross_validation_Run7'+suffix)
                    self.assertEqual(paths['png'].name,'cross_validation_Run7'+suffix+'_summary.png')


@unittest.skipUnless(shutil.which('root'),'ROOT unavailable')
class CrossValidationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp=tempfile.TemporaryDirectory(prefix='hidra cross validation ')
        cls.base=Path(cls.temp.name)
        cls.source=cls.fixture('raw file')

    @classmethod
    def tearDownClass(cls):cls.temp.cleanup()

    @classmethod
    def fixture(cls,name,mode='',events=80):
        source=cls.base/(name+'.root')
        source.with_suffix('.metadata.json').write_text(json.dumps(metadata()))
        call=f'{REPO}/tests/MakeCrossValidationFixture.C({json.dumps(str(source))},{json.dumps(mode)},{events})'
        result=subprocess.run(['root','-l','-b','-q',call],capture_output=True,text=True)
        if result.returncode:raise RuntimeError(result.stdout+result.stderr)
        return source

    def call(self,source=None,output='normal',extra=(),success=True):
        result=subprocess.run([sys.executable,str(REPO/'cross_validate_attenuation.py'),
                               str(source or self.source),'--output-dir',str(self.base/output),*extra],
                              capture_output=True,text=True)
        self.assertEqual(result.returncode==0,success,result.stdout+result.stderr)
        return result

    def record(self,output,label='cross_validation_Run7'):
        return json.loads((self.base/output/'processing'/label/'processing.json').read_text())

    def test_paired_statistics_have_known_values(self):
        code=('hidra::cross_validation::Samples s; s.Add(10,12,11); s.Add(20,18,19); s.Add(30,31,29); '
              'std::cout << "STATS:" << s.Report().dump() << std::endl; gSystem->Exit(0);')
        result=subprocess.run(['root','-l','-b','-q','-e',f'#include "{REPO}/CrossValidateAttenuation.C"',
                               '-e',code],capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        value=json.loads(next(line[6:] for line in result.stdout.splitlines() if line.startswith('STATS:')))
        comparison=value['processed_vs_legacy']
        self.assertAlmostEqual(comparison['ratio'],61/60)
        self.assertAlmostEqual(comparison['mean_difference'],1/3)
        self.assertAlmostEqual(comparison['difference_sem'],math.sqrt(13)/3)
        self.assertAlmostEqual(comparison['ratio_sem'],math.sqrt(163/108)/20)

    def test_expected_counts_reports_and_reproducibility(self):
        original=self.source.read_bytes()
        self.call()
        record=self.record('normal');report=record['cross_validation']['results']
        self.assertEqual(record['simulation'],metadata())
        settings=record['postprocessing']['settings']
        self.assertTrue(settings['attenuate_scin'] and settings['attenuate_cher'])
        self.assertEqual(settings['scin_attenuation_length_mm'],1234.)
        self.assertEqual(settings['cher_attenuation_length_mm'],2345.)
        self.assertEqual(report['events'],80)
        self.assertEqual([m['readout'] for m in report['modules']],['SiPM','PMT','SiPM'])
        # Unattenuated distance-underflow cell and saturated distance-overflow
        # cell both belong to module 2. All arrivals, including overflow, count.
        factors=sum(1+e%5 for e in range(80) if e!=1)
        expected2=factors*10.*9.5+79*5.*9.5*math.exp(-2500./1234.)
        module2=report['modules'][2]['scintillation']
        self.assertAlmostEqual(module2['sd_expectation']['total'],expected2,places=8)
        p = 9.5/20.
        far = p*math.exp(-2500./1234.)
        variance = factors*200*p*(1-p)+79*100*far*(1-far)
        self.assertAlmostEqual(module2['binomial_variance'],variance,places=8)
        module0=report['modules'][0]['scintillation']
        expected0=sum(1+e%3 for e in range(80) if e!=1)*20.*9.5*math.exp(-5./1234.)
        self.assertAlmostEqual(module0['sd_expectation']['total'],expected0,places=8)
        self.assertEqual(module2['binning']['distance_underflow']['cells'],79)
        self.assertEqual(module2['binning']['distance_overflow']['cells'],79)
        self.assertAlmostEqual(module0['binning']['arrival_overflow']['expected'],expected0,places=8)
        for signal in ('scintillation','cherenkov'):
            total=report['totals'][signal]
            for kind in ('legacy','processed','sd_expectation'):
                self.assertAlmostEqual(total[kind]['total'],sum(m[signal][kind]['total'] for m in report['modules']))
            self.assertLess(abs(total['processed_binomial_pull']),5.)
        self.assertEqual(record['execution']['cleanup']['status'],'removed')
        self.assertEqual(self.source.read_bytes(),original)
        out=self.base/'normal'
        self.assertFalse(list(out.glob('processed_*.root')))
        self.assertEqual(len(list(out.rglob('*.json'))),1)
        self.assertFalse(list(out.rglob('*.C')))
        for name in ('cross_validation_Run7.root','cross_validation_Run7.pdf','cross_validation_Run7_summary.png'):
            self.assertGreater((out/name).stat().st_size,1000)
        root=out/'cross_validation_Run7.root'
        expression=(f'TFile f({json.dumps(str(root))});auto* t=f.Get<TTree>("module_events");'
                    'if(!t||t->GetEntries()!=80)gSystem->Exit(1);'
                    't->GetEntry(1);if(t->GetLeaf("EventID")->GetValue()!=999)gSystem->Exit(1);'
                    'if(!f.Get("scintillation/Module2/difference")||!f.Get("CrossValidationResults"))gSystem->Exit(1);'
                    'gSystem->Exit(0);')
        result=subprocess.run(['root','-l','-b','-q','-e',expression],capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.call(output='repeat')
        self.assertEqual(report,self.record('repeat')['cross_validation']['results'])
        self.call(output='normal',extra=('--events','0'))
        records=list((out/'processing').glob('cross_validation_Run7_*/processing.json'))
        self.assertEqual(len(records),1)
        empty=json.loads(records[0].read_text())['cross_validation']['results']
        self.assertEqual(empty['events'],0)
        self.assertIsNone(empty['totals']['scintillation']['processed_vs_legacy']['ratio'])

    def test_biased_attenuation_and_swapped_map_are_visible(self):
        for mode in ('wrong-attenuation','swapped-map'):
            source=self.fixture(mode,mode)
            self.call(source,output=mode)
            result=self.record(mode)['cross_validation']['results']
            target=result['modules'][1 if mode=='wrong-attenuation' else 0]['scintillation']['processed_vs_legacy']
            self.assertTrue(target['zero_outside_pointwise_ci95'])
            self.assertGreater(abs(target['ratio']-1.),.15)
            self.assertEqual(self.record(mode)['execution']['status'],'complete') # Diagnostic, no physics gate.

    def test_embedded_metadata_and_input_errors(self):
        source=self.fixture('embedded','embedded',events=2)
        source.with_suffix('.metadata.json').unlink()
        self.call(source,output='embedded')
        self.assertEqual(self.record('embedded')['simulation'],metadata())
        self.assertIn('parameters/SimulationMetadata',self.record('embedded')['execution']['metadata_source'])
        source=self.fixture('bad-vector','bad-vector',events=2)
        self.call(source,output='bad-vector',success=False)
        record=self.record('bad-vector')
        self.assertEqual(record['execution']['status'],'failed')
        self.assertEqual(record['execution']['cleanup']['status'],'retained')
        self.assertTrue((self.base/'bad-vector/processed_cross_validation_Run7.root').is_file())
        self.assertFalse((self.base/'bad-vector/cross_validation_Run7.root').exists())
        # An output that omitted SD data is rejected before the event loop.
        processed=self.base/'bad-vector/processed_cross_validation_Run7.root'
        self.call(processed,output='no-sd',success=False)
        self.assertEqual(self.record('no-sd')['cross_validation']['input_check']['status'],'failed')
        self.call(output='invalid-events',extra=('--events','-2'),success=False)


if __name__=='__main__':unittest.main()
