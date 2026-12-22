#!/usr/bin/env python3
"""Compare SD postprocessing with legacy attenuated module signals.

For each input, match the legacy settings and compare signals tower by tower.
The ROOT macro produces plots and a numerical report for the processing record.

Usage: python3 digitization/cross_validate_attenuation.py INPUT.root [INPUT2.root ...]

Requires Python 3.9+, ROOT and the compiled digitization program.
Attenuation lengths must be recorded in simulation signal_helper_defaults.
The production postprocessor is rerun with those lengths and the legacy yields.
Inputs must retain SD cells and legacy VectorSignals/VecSPMT/VecCPMT branches.

Outputs default to analysis/cross_validation_<run label>.root, .pdf, and
_summary.png. One processing.json and stage logs go in the matching
analysis/processing/cross_validation_<run label>/ directory. Repeats receive
timestamps. Physics agreement is reported diagnostically, without a pass/fail
tolerance. Input/processing errors return nonzero and retain the intermediate.
"""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import run_pipeline as pipeline

REPO = pipeline.REPO
RESULT_MARKER = 'HIDRA_CROSS_VALIDATION_JSON:'


def cpp_string(value):
    # JSON string escapes are also valid C++ escapes for our UTF-8 path strings.
    return json.dumps(str(value), ensure_ascii=False)


def root_command(root, include, call):
    # Separate interpreter commands load declarations before compiling the call.
    checked = (f'try {{ {call}; }} catch (const std::exception& e) {{ '
               'std::cerr << e.what() << std::endl; gSystem->Exit(1); } gSystem->Exit(0);')
    return [root, '-l', '-b', '-q', '-e', f'#include {cpp_string(include)}', '-e', checked]


def root_driver(root, name, include, call, execute):
    execute(name, root_command(root, include, call))



def embedded_metadata(source, root):
    expression = ('TFile input(' + cpp_string(source) + '); '
                  'auto* item = input.Get<TNamed>("parameters/SimulationMetadata"); '
                  'if (!item) gSystem->Exit(1); std::cout << "METADATA " << item->GetTitle() << std::endl;')
    result = subprocess.run([root, '-l', '-b', '-q', '-e', expression], capture_output=True, text=True)
    for line in result.stdout.splitlines():
        if line.startswith("METADATA "):
            return json.loads(line[9:])
    raise ValueError(f"No simulation metadata for {source}")


def metadata_for(source, override, config):
    candidate = override or source.with_suffix('.metadata.json')
    if override or candidate.is_file():
        metadata = pipeline.read_json(candidate)
        origin = str(candidate)
    else:
        metadata = embedded_metadata(source, config['root'])
        origin = 'parameters/SimulationMetadata in ' + str(source)
    if not isinstance(metadata, dict) or not isinstance(metadata.get('geometry'), dict):
        raise ValueError(f'full simulation metadata with geometry required: {origin}')
    defaults = metadata.get('signal_helper_defaults', {})
    if not isinstance(defaults, dict):
        raise ValueError(f'signal_helper_defaults must be an object: {origin}')
    for key in ('scin_attenuation_length_mm', 'cher_attenuation_length_mm'):
        number = defaults.get(key)
        if isinstance(number, bool) or not isinstance(number, (int, float)) or not math.isfinite(number) or number <= 0:
            raise ValueError(f'missing/invalid signal_helper_defaults.{key}: {origin}')
    return metadata, origin


def reserve_outputs(source, root, metadata):
    supporting = root/'processing'
    supporting.mkdir(parents=True, exist_ok=True)
    base = 'cross_validation_' + pipeline.output_label(source, metadata)
    stamp = pipeline.processing_timestamp()
    attempt = 0
    while True:
        suffix = '' if not attempt else '_' + stamp + (f'_{attempt}' if attempt > 1 else '')
        label = base + suffix
        paths = {kind: root/(label + extension) for kind, extension in (
            ('root', '.root'), ('pdf', '.pdf'), ('png', '_summary.png'))}
        paths['processed'] = root/('processed_' + label + '.root')
        directory = supporting/label
        if any(path.exists() for path in paths.values()):
            attempt += 1
            continue
        try:
            directory.mkdir()
        except FileExistsError:
            attempt += 1
            continue
        paths.update(directory=directory, record=directory/'processing.json', label=label)
        return paths


def run_input(source, config, args):
    metadata, origin = metadata_for(source, args.metadata, config)
    paths = reserve_outputs(source, args.output_dir, metadata)
    defaults = metadata['signal_helper_defaults']
    # For the legacy comparison only, reproduce the saved online response.
    study = pipeline.read_json(pipeline.HERE / 'config.json')
    post = study['postprocess']
    for group in ('pmt', 'sipm'):
        scin = post[group]['scintillation']
        cher = post[group]['cherenkov']
        scin['attenuation_enabled'] = cher['attenuation_enabled'] = True
        scin['attenuation_length_mm'] = defaults['scin_attenuation_length_mm']
        cher['attenuation_length_mm'] = defaults['cher_attenuation_length_mm']
        scin['pe_per_MeV'] = defaults.get('scin_pe_per_MeV', scin['pe_per_MeV'])
        cher['pe_per_photon'] = defaults.get('cher_pe_per_photon', cher['pe_per_photon'])
    settings = dict(events=args.events, seed=post['seed'], attenuate_scin=True, attenuate_cher=True,
                    scin_pe_per_MeV=scin['pe_per_MeV'], cher_pe_per_photon=cher['pe_per_photon'],
                    scin_attenuation_length_mm=scin['attenuation_length_mm'],
                    cher_attenuation_length_mm=cher['attenuation_length_mm'])
    execution = dict(command='cross_validate_attenuation', label=paths['label'],
                     source=str(source), source_bytes=source.stat().st_size,
                     source_mtime_ns=source.stat().st_mtime_ns, metadata_source=origin,
                     started=pipeline.local_time(), root_executable=config['root'],
                     status='running', outputs=[], cleanup={'status': 'not_required'})
    record = dict(schema_version=1, simulation=metadata,
                  postprocessing={'settings': settings},
                  digitization={'execution': {'status': 'not_requested'}},
                  cross_validation={'assessment': 'diagnostic'}, execution=execution)

    def save():
        pipeline.write_json(paths['record'], record)

    def execute(name, command):
        section = record['postprocessing'] if name in ('postprocess', 'validate_processed') else record['cross_validation']
        key = 'validation' if name == 'validate_processed' else 'execution' if name != 'input_check' else 'input_check'
        log = paths['directory']/(name + '.log')
        step = dict(command=command, log=str(log), started=pipeline.local_time(), status='running')
        section[key] = step
        save()
        print(f'{paths["label"]}: {name}', flush=True)
        start = time.monotonic()
        try:
            with log.open('w') as stream:
                completed = subprocess.run(command, cwd=paths['directory'], stdout=stream,
                                           env=pipeline.runtime_environment(pipeline.find_executable()) if name == "postprocess" else None, stderr=subprocess.STDOUT)
            step['returncode'] = completed.returncode
            if completed.returncode:
                raise RuntimeError(f'{name} exited {completed.returncode}; see {log}')
            step['status'] = 'complete'
        except Exception as error:
            step.update(status='failed', error=str(error))
            raise
        finally:
            step.update(seconds=round(time.monotonic()-start, 3), finished=pipeline.local_time())
            save()

    save()
    try:
        version = subprocess.run([config['root'], '--version'], capture_output=True, text=True)
        execution['root_version'] = (version.stdout + version.stderr).strip()
        root_driver(config['root'], 'input_check', pipeline.HERE/'CrossValidateAttenuation.C',
                             f'CheckCrossValidationInput({cpp_string(source)})', execute)
        with tempfile.TemporaryDirectory(prefix='.stage-', dir=args.output_dir) as temporary:
            temp = Path(temporary)
            processed = temp/'processed.root'
            pipeline.write_json(temp / 'study.json', study)
            pipeline.write_json(temp / 'metadata.json', metadata)
            execute('postprocess', [str(pipeline.find_executable()), 'postprocess', str(source),
                    '--config', str(temp / 'study.json'), '--metadata', str(temp / 'metadata.json'),
                    '--events', str(args.events), '--output', str(processed)])
            # Keep the intermediate PE file for diagnosis until the comparison succeeds.
            processed.replace(paths['processed'])
            execution['cleanup'] = dict(status='pending', path=str(paths['processed']))
            save()
            staged = {kind: temp/paths[kind].name for kind in ('root', 'pdf', 'png')}
            arguments = [source, paths['processed'], paths['record'], staged['root'], staged['pdf'], staged['png']]
            call = ('auto report = CrossValidateAttenuation(' +
                    ','.join(cpp_string(path) for path in arguments) +
                    '); std::cout << "' + RESULT_MARKER + '" << report.dump() << std::endl')
            root_driver(config['root'], 'cross_validation', pipeline.HERE/'CrossValidateAttenuation.C', call, execute)
            report = None
            with (paths['directory']/'cross_validation.log').open() as stream:
                for line in stream:
                    if line.startswith(RESULT_MARKER):
                        report = json.loads(line[len(RESULT_MARKER):])
            if report is None:
                raise RuntimeError('comparison did not return a numerical report')
            record['cross_validation']['results'] = report
            for kind, path in staged.items():
                if not path.is_file() or path.stat().st_size == 0:
                    raise RuntimeError(f'missing cross-validation artifact: {path}')
            for kind, path in staged.items():
                path.replace(paths[kind])
                execution['outputs'].append(str(paths[kind]))
                save()
        paths['processed'].unlink()
        execution['cleanup']['status'] = 'removed'
        execution.update(status='complete', finished=pipeline.local_time())
        save()
        print(f'{paths["label"]}: {report["events"]} events; diagnostic comparison completed', flush=True)
        for signal, values in report['totals'].items():
            ratio = values['processed_vs_legacy']['ratio']
            expected = values['expectation_vs_legacy']['ratio']
            fmt = lambda value: 'undefined' if value is None else f'{value:.6g}'
            print(f'  {signal}: processed/legacy={fmt(ratio)}, SD expectation/legacy={fmt(expected)}', flush=True)
        print(f'  plots: {paths["pdf"]}\n  numerical record: {paths["record"]}', flush=True)
    except Exception as error:
        execution.update(status='failed', error=str(error), finished=pipeline.local_time())
        if paths['processed'].exists():
            execution['cleanup'] = dict(status='retained', path=str(paths['processed']))
        save()
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('inputs', nargs='+', type=Path)
    parser.add_argument('--metadata', type=Path, help='explicit full simulation metadata JSON')
    parser.add_argument('--events', type=int, default=-1, help='first N entries; -1 selects all')
    parser.add_argument('--root', default='root', help='ROOT executable in the active runtime')
    parser.add_argument('--output-dir', type=Path, default=REPO/'analysis')
    args = parser.parse_args(argv)
    try:
        if args.events < -1:
            raise ValueError('events must be -1 or nonnegative')
        sources = [path.expanduser().resolve() for path in args.inputs]
        if len(set(sources)) != len(sources):
            raise ValueError('duplicate inputs')
        for source in sources:
            if not source.is_file():
                raise ValueError(f'input does not exist: {source}')
        args.output_dir = args.output_dir.expanduser().resolve()
        args.metadata = args.metadata.expanduser().resolve() if args.metadata else None
        config = {'root': pipeline.executable(args.root)}
        for source in sources:
            run_input(source, config, args)
        return 0
    except (ValueError, KeyError, TypeError, OSError, RuntimeError) as error:
        print(f'cross_validate_attenuation: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
