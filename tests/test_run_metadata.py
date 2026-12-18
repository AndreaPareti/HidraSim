"""Optional Geant4 provenance regression; run in the Geant4 runtime environment.

Set HIDRA_SIMULATION to the rebuilt executable. Optionally set
HIDRA_SIMULATION_REFERENCE to compare event data to the preceding executable.
"""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

SIM=os.environ.get('HIDRA_SIMULATION')
REFERENCE=os.environ.get('HIDRA_SIMULATION_REFERENCE')
REPO=Path(__file__).resolve().parents[1]


@unittest.skipUnless(SIM and Path(SIM).is_file(), 'set HIDRA_SIMULATION with Geant4 runtime configured')
class RunMetadataTests(unittest.TestCase):
    def test_no_offline_mode(self):
        result = subprocess.run([SIM, "-smearing", "offline"], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("DREMTubes usage", result.stdout + result.stderr)

    def test_master_only_multiple_runs_and_numerics(self):
        with tempfile.TemporaryDirectory(prefix='hidra-run-metadata-') as temp:
            base=Path(temp)
            beam=base/'beam.mac'
            beam.write_text('/gps/particle mu-\n/gps/ene/type Mono\n/gps/ene/mono 120 GeV\n'
                            '/gps/direction 0 0 1\n/gps/pos/type Point\n/gps/pos/centre 0 0 -350 cm\n')
            macro=base/'run.mac'
            macro.write_text('/control/verbose 0\n/run/verbose 0\n/event/verbose 0\n/tracking/verbose 0\n'
                '/tbgeo/xshift -56.76 mm\n/tbgeo/yshift -1.63 mm\n/tbgeo/horizrot 2.55 deg\n'
                '/tbgeo/vertrot 2.5 deg\n/random/setSeeds 12345 67890\n/run/initialize\n'
                f'/control/execute {beam}\n/run/beamOn 2\n/run/beamOn 1\n')
            for threads in (1,2):
                directory=base/f't{threads}';directory.mkdir()
                with (directory/'simulation.log').open('w') as log:
                    subprocess.run([SIM,'-m',str(macro),'-t',str(threads)],cwd=directory,stdout=log,stderr=subprocess.STDOUT,check=True)
                sidecars=sorted(directory.glob('*.metadata.json'))
                self.assertEqual(len(sidecars),2)
                for run,path in enumerate(sidecars):
                    metadata=json.loads(path.read_text())
                    self.assertEqual(metadata['run_id'],run)
                    self.assertEqual(metadata['threads'],threads)
                    self.assertEqual(metadata['requested_events'],2 if run==0 else 1)
                    # The production geometry is TB2026.
                    self.assertEqual(metadata['geometry']['active_modules'],80)
                    self.assertAlmostEqual(metadata['geometry']['horizontal_rotation_deg'],2.55)
                    self.assertEqual(set(metadata), {
                        'schema_version', 'run_id', 'threads', 'requested_events',
                        'geant4_version', 'command_line', 'commands_through_run_start',
                        'geometry', 'binning', 'timing', 'signal_helper_defaults', 'software', 'physics', 'readout',
                    })
                    self.assertTrue(metadata['geometry']['backscatter_enabled'])
                    self.assertEqual(metadata['readout'], {
                        'step_seed': 12345, 'scin_pe_per_MeV': 20., 'cher_pe_per_photon': .50})
                    defaults=metadata['signal_helper_defaults']
                    self.assertEqual(defaults['scin_pe_per_MeV'], 9.5)
                    self.assertEqual(defaults['cher_pe_per_photon'], .153)
                    self.assertTrue({'scin_attenuation_length_mm','cher_attenuation_length_mm'} <= set(defaults))
                    self.assertEqual(metadata['timing']['propagation_model'],'axial_refractive_index')
                    self.assertFalse(metadata['timing']['scintillation_emission_delay_enabled'])
                    self.assertEqual(metadata['timing']['scintillation_decay_time_ns'],0.0)
                    self.assertEqual(set(metadata['software']),{'git_commit','edited_over_last_commit'})
                    self.assertAlmostEqual(defaults['scin_attenuation_length_mm'],3670.0)
                    self.assertAlmostEqual(defaults['cher_attenuation_length_mm'],3809.0)
                    self.assertTrue(metadata['command_line'])
                    self.assertTrue(metadata['commands_through_run_start'])
                    # Raw branch labels omit units; metadata remains explicitly
                    # unit-bearing and the numerical values must still agree.
                    root_file=path.with_suffix('').with_suffix('.root')
                    expression=(f'TFile file({json.dumps(str(root_file))});'
                        'auto* tree=file.Get<TTree>("DREMTubesout");'
                        'if(!tree||!tree->GetBranch("CaloTimeStart")||!tree->GetBranch("CaloDistanceStart")||'
                        '!tree->GetBranch("ScintillationEffectiveVelocity")||tree->GetBranch("CaloTimeStart_ns"))gSystem->Exit(1);'
                        'if(!tree->GetBranch("DREMTScin.nDetectedPE")||!tree->GetBranch("DREMTCher.nDetectedPE")||'
                        '!tree->GetBranch("BackscatterEnergy")||!tree->GetBranch("VectorSignals")||'
                        '!tree->GetBranch("VectorSignalsCher")||tree->GetBranch("DREMTScin.energy")||tree->GetBranch("DREMTCher.energy"))gSystem->Exit(1);'
                        'tree->GetEntry(0);'
                        f'if(std::abs(tree->GetLeaf("CaloTimeBinWidth")->GetValue()-{metadata["binning"]["time_bin_width_ns"]})>1.e-12)gSystem->Exit(1);'
                        f'if(std::abs(tree->GetLeaf("CaloDistanceBinWidth")->GetValue()-{metadata["binning"]["distance_bin_width_mm"]})>1.e-12)gSystem->Exit(1);'
                        'gSystem->Exit(0);')
                    result=subprocess.run(['root','-l','-b','-q','-e',expression],capture_output=True,text=True)
                    self.assertEqual(result.returncode,0,result.stdout+result.stderr)
                if threads != 1:
                    continue
                # Equal transport seeds must give identical legacy vectors and truth.
                if REFERENCE:
                    other = base / 'reference'
                    other.mkdir()
                    with (other / 'simulation.log').open('w') as log:
                        subprocess.run([REFERENCE, '-m', str(macro), '-t', '1'], cwd=other,
                                       stdout=log, stderr=subprocess.STDOUT, check=True)
                    for run in (0, 1):
                        filename = f'DREMTubesout_Run{run}.root'
                        compare = (f'{REPO}/tests/CompareReadout.C("{other / filename}",'
                                   f'"{directory / filename}","DREMTubesout",2,true)')
                        result = subprocess.run(['root', '-l', '-b', '-q', compare], capture_output=True, text=True)
                        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


if __name__=='__main__':unittest.main()
