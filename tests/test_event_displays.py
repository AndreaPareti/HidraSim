"""Digitized-only timing export and event display regressions."""
import copy
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('event_displays', REPO/'analysis/timing/make_event_displays.py')
display = importlib.util.module_from_spec(spec);spec.loader.exec_module(display)


def metadata():
    return {'commands_through_run_start': ['/gps/direction 0 0 1', '/gps/pos/centre 0 0 -3500 mm'],
            'geometry': {'module_length_mm': 2500., 'horizontal_rotation_deg': 0., 'vertical_rotation_deg': 0.},
            'timing': {'propagation_model': 'axial_refractive_index', 'scintillation_refractive_index': 1.59,
                       'cherenkov_refractive_index': 1.49}}


class DisplayModelTests(unittest.TestCase):
    def test_inclusive_gate_and_no_implicit_depth_cut(self):
        rows = [{'toa': t, 'input': pe} for t, pe in [(16.,1),(24.,1),(15.99,1),(24.01,1),
                 (float('nan'),1),(float('inf'),1),(None,1),(20.,0)]]
        self.assertEqual([x['toa'] for x in display.selected_channels(rows,16.,24.)],[16.,24.])
        model = metadata();beam = display.beam_reference(model)
        event = {'pdg': -11, 'kinetic_energy_MeV': 10000.}
        mass = .51099895;kinetic=event['kinetic_energy_MeV']
        beta=math.sqrt(kinetic*(kinetic+2*mass))/(kinetic+mass)
        for signal, index in [(0,1.59),(1,1.49)]:
            for distance in [-100.,0.,1000.,3000.]:
                channel={'type':signal,'x':0.,'y':0.,'input':10}
                channel['toa']=4750./(beta*display.C_MM_NS)+distance*(index-1./beta)/display.C_MM_NS
                self.assertAlmostEqual(display.apparent_distance(channel,event,model,beam),distance)

    def test_beam_reference_and_unsupported_models(self):
        model=metadata()
        model['commands_through_run_start'] += ['/gps/direction 0 0 -1','/gps/direction 0 0 2',
                                                '/gps/position 0 0 -3 m','/gps/time 0.001 us']
        self.assertEqual(display.beam_reference(model),(-3000.,1.))
        model['commands_through_run_start'].append('/gps/direction 1 0 1')
        with self.assertRaisesRegex(ValueError,'global \\+Z'):
            display.beam_reference(model)
        model=metadata();model['timing']['propagation_model']='angular'
        with self.assertRaisesRegex(ValueError,'axial_refractive_index'):
            display.apparent_distance({'toa':20.,'type':0,'x':0.,'y':0.},
                                      {'pdg':11,'kinetic_energy_MeV':10000.},model,(-3500.,0.))


@unittest.skipUnless(shutil.which('root'),'ROOT unavailable')
class TimingExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp=tempfile.TemporaryDirectory(prefix='hidra-event-displays-')
        cls.base=Path(cls.temp.name)
        cls.input=cls.base/'digitized sample.root'
        subprocess.run(['root','-l','-b','-q',f'{REPO}/tests/MakeTimingFixture.C({json.dumps(str(cls.input))})'],
                       check=True,capture_output=True,text=True)

    @classmethod
    def tearDownClass(cls):cls.temp.cleanup()

    def export(self,source=None,events=2,minimum=16.,maximum=24.,success=True):
        output=self.base/'timing.json'
        call=f'ExportTiming({json.dumps(str(source or self.input))},{json.dumps(str(output))},{events},{minimum},{maximum})'
        result=subprocess.run(['root','-l','-b','-q','-e',f'#include {json.dumps(str(REPO/"analysis/timing/ExportTiming.C"))}',
                               '-e',call],capture_output=True,text=True)
        self.assertEqual(result.returncode==0,success,result.stdout+result.stderr)
        return json.loads(output.read_text()) if success else None

    def test_final_only_selection_alignment_and_boundaries(self):
        before=hashlib.sha256(self.input.read_bytes()).hexdigest()
        result=self.export()
        self.assertEqual([x['event'] for x in result['events']],[2,7])
        self.assertEqual(result['events'][0]['channels'],[])
        channels=result['events'][1]['channels']
        self.assertEqual(len(channels),8)
        for signal in [0,1]:
            sipm=[x for x in channels if x['type']==signal and x['readout']==0]
            self.assertEqual([x['toa'] for x in sipm],[16.,20.,24.])
            self.assertIsNone(sipm[1]['tot'])
            pmt=[x for x in channels if x['type']==signal and x['readout']==1][0]
            self.assertEqual((pmt['x'],pmt['y']),(-4.,0.))
        self.assertEqual(len(self.export(events=-1)['events']),3)
        exact=self.export(minimum=24.,maximum=24.)['events'][1]['channels']
        self.assertEqual([x['toa'] for x in exact],[24.,24.])
        self.assertEqual(hashlib.sha256(self.input.read_bytes()).hexdigest(),before)

    def test_bad_inputs_preserve_existing_export(self):
        output=self.base/'timing.json';output.write_text('{"previous":true}\n')
        for failure in ['duplicate','mismatch','missing_metadata']:
            source=self.base/(failure+'.root')
            subprocess.run(['root','-l','-b','-q',f'{REPO}/tests/MakeTimingFixture.C({json.dumps(str(source))},{json.dumps(failure)})'],
                           check=True,capture_output=True,text=True)
            self.export(source=source,success=False)
            self.assertEqual(json.loads(output.read_text()),{'previous':True})
        self.export(minimum=24.,maximum=16.,success=False)

    def test_3d_distance_limit_pmt_pe_and_empty_events(self):
        if importlib.util.find_spec('matplotlib') is None:self.skipTest('Matplotlib unavailable')
        from mpl_toolkits.mplot3d import Axes3D
        data=self.export()
        output=self.base/'plots';output.mkdir()
        plotted=[]
        original_scatter=Axes3D.scatter
        def capture_scatter(ax,xs,ys,zs,*args,**kwargs):
            plotted.append((ax,list(xs),list(kwargs.get('c',[]))))
            return original_scatter(ax,xs,ys,zs,*args,**kwargs)
        with patch.object(Axes3D,'scatter',new=capture_scatter):
            summary=display.plot_events(copy.deepcopy(data),output)
        self.assertEqual([x['channels'] for x in summary['events']],[0,8])
        self.assertGreater(summary['events'][1]['outside_fibre'],0)
        self.assertEqual([x['channels_3d'] for x in summary['events']],[0,5])
        self.assertEqual(summary['events'][1]['channels_over_2500_mm'],3)
        self.assertEqual(summary['distance_max_3d_mm'],2500.)
        # Inspect actual renderer inputs: PMTs contribute 7 PE, SiPM charge is 10.
        self.assertCountEqual([c for ax,xs,colours in plotted for c in colours],[10.,10.,7.,10.,7.])
        self.assertEqual(sum(len(xs) for ax,xs,colours in plotted),5)
        for ax,xs,colours in plotted:
            self.assertEqual(ax.get_xlim(),(0.,2500.))
            self.assertTrue(all(0 <= value <= 2500. for value in xs))
        for event in summary['events']:
            self.assertEqual(event['channels_2d'],event['channels'])
            self.assertLessEqual(event['channels_3d'],event['channels_2d'])
            for key in ['2d','3d']:self.assertGreater((output/event[key]).stat().st_size,1000)
        self.assertTrue((output/'index.html').is_file())
        exported=json.loads((output/'timing-channels.json').read_text())
        self.assertEqual(len(exported['events'][1]['channels']),8)


if __name__=='__main__':unittest.main()
