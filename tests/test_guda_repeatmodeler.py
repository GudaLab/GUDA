"""Focused runner regressions using small executable stand-ins, never containers."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

BASE = Path(__file__).resolve().parents[1]
RUNNER = BASE / 'bin/guda_repeatmodeler.py'

COMMON = '''\
#!/usr/bin/env python3
import json, os, pathlib, subprocess, sys
from pathlib import Path
with open(os.environ['GUDA_TEST_CALLS'], 'a') as calls:
    calls.write(json.dumps({'program': Path(sys.argv[0]).name, 'args': sys.argv[1:],
                            'home': os.environ.get('HOME'), 'cwd': os.getcwd(),
                            'executable': str(Path(sys.argv[0]).absolute())}) + '\\n')
mode = os.environ.get('GUDA_TEST_MODE', 'success')
'''

FAMDB = COMMON + '''\
assert sys.argv[1:3] == ['-i', os.environ['GUDA_TEST_DATA']]
assert sys.argv[3:] == ['info']
if mode == 'famdb_fail':
    print('FamDB cannot read supplied data', file=sys.stderr)
    sys.exit(23)
print('FamDB Creation Format Version : 3.0.0')
print('Database : Dfam')
print('Version  : ' + ('3.9' if mode == 'version_mismatch' else '4.0'))
print('Date     : 2026-01-01')
'''

CLASSIFIER = COMMON + '''\
runtime = Path(sys.argv[0]).resolve().parent
assert (runtime / 'Libraries/PROT-Dfam_4.0/repeatpeps.lib.psq').is_file()
assert (runtime / 'Libraries/CONS-Dfam_4.0/reference.fa.nsq').is_file()
assert (runtime / 'Support.pm').is_symlink()
subprocess.run([os.environ['FAMDB_DIR'] + '/famdb.py', 'info'], check=True)
if mode == 'classifier_fail':
    print('Classifier failed after valid FamDB preflight', file=sys.stderr)
    sys.exit(7)
if mode == 'missing_outputs':
    sys.exit(0)
if mode == 'unclassified':
    sequence = '>family1 description\\nACGT\\n>family2 description\\nACGTAC\\n'
elif mode == 'truncated':
    sequence = '>family1#Unknown description\\nACGT\\n'
else:
    sequence = '>family1#Unknown description\\nACGT\\n>family2#DNA/hAT description\\nGTACGT\\n'
Path('consensi.fa.classified').write_text(sequence)
Path('families-classified.stk').write_text('# STOCKHOLM 1.0\\n#=GF ID family1\\nmember ACGT\\n//\\n# STOCKHOLM 1.0\\n#=GF ID family2\\nmember ACGTAC\\n//\\n')
print('classification complete')
'''

# Perl FindBin is the same installation-location mechanism as the real program.
MODELER = r'''#!/usr/bin/env perl
use strict;
use FindBin;
use JSON::PP;
use Cwd qw(getcwd);
open(my $calls, '>>', $ENV{'GUDA_TEST_CALLS'}) or die $!;
print $calls encode_json({program=>'RepeatModeler', args=>\@ARGV,
  home=>$ENV{'HOME'}, cwd=>getcwd(), executable=>"$FindBin::RealBin/RepeatModeler"}), "\n";
close($calls);
print "RepeatModeler mock using $FindBin::RealBin\n";
exit(42) if $ENV{'GUDA_TEST_MODE'} eq 'modeler_fail';
mkdir('RM_test') or die $!;
open(my $raw, '>', 'RM_test/consensi.fa') or die $!;
print $raw ">family1 description\nACGT\n>family2 description\nACGTAC\n";
close($raw);
open(my $stk, '>', 'RM_test/families.stk') or die $!;
print $stk "# STOCKHOLM 1.0\n#=GF ID family1\nmember ACGT\n//\n";
close($stk);
chdir('RM_test') or die $!;
system("$FindBin::RealBin/RepeatClassifier", '-consensi', 'consensi.fa', '-stockholm', 'families.stk');
# Intentionally emulate the upstream bug: ignore child status, return zero.
exit(0);
'''


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class RunnerTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='case_', dir=Path(__file__).parent)
        self.root = Path(self.temp.name)
        self.install = self.root / 'installed'
        self.install.mkdir()
        for name, code in {'famdb.py': FAMDB, 'RepeatModeler': MODELER,
                           'RepeatClassifier': CLASSIFIER,
                           'BuildDatabase': COMMON + "print('BuildDatabase complete')\n",
                           'RepModelConfig.pm': '1;\n', 'Support.pm': '1;\n'}.items():
            target = self.install / name
            target.write_text(code)
            target.chmod(0o755)
        self.resources = self.root / 'RM_Libraries'
        (self.resources / 'famdb').mkdir(parents=True)
        h5 = self.resources / 'famdb/dfam40_full.0.h5'
        h5.write_bytes(b'mock H5 payload used only with mock famdb')
        for relative, sequence, extensions in (
                ('PROT-Dfam_4.0/repeatpeps.lib', '>protein1#DNA/hAT\\nMKKL\\n', ['psq','pin','phr']),
                ('CONS-Dfam_4.0/reference.fa', '>DF0001#DNA/hAT\\nACGT\\n', ['nsq','nin','nhr'])):
            reference = self.resources / 'reference_cache' / relative
            reference.parent.mkdir(parents=True)
            reference.write_text(sequence.replace('\\n', '\n'))
            for extension in extensions:
                Path(str(reference) + '.' + extension).write_text('mock index\n')
        self.manifest = {'schema_version': 1, 'dfam_release': 'Dfam_4.0', 'dfam_version': '4.0',
                         'famdb_format_version': '3.0.0', 'reference_cache': 'reference_cache',
                         'famdb_data': 'famdb', 'protein_count': 1, 'consensus_count': 1,
                         'data_files': [{'name': h5.name, 'size_bytes': h5.stat().st_size, 'sha256': digest(h5)}]}
        self.write_manifest()
        (self.resources / '.dfam_setup_done').touch()
        self.assembly = self.root / 'assembly.fa'
        self.assembly.write_text('>contig1\nACGTACGT\n')
        self.calls_path = self.root / 'calls.jsonl'
        self.output = self.root / 'repeatmodeler_out'
        self.env = os.environ.copy()
        self.env.update({'PATH': str(self.install) + os.pathsep + self.env['PATH'],
                         'GUDA_TEST_CALLS': str(self.calls_path),
                         'GUDA_TEST_DATA': str((self.resources / 'famdb').resolve()),
                         'GUDA_TEST_MODE': 'success'})
        self.original_hashes = {str(path): digest(path) for folder in [self.install, self.resources]
                                for path in folder.rglob('*') if path.is_file()}

    def tearDown(self):
        self.temp.cleanup()

    def write_manifest(self):
        (self.resources / 'manifest.json').write_text(json.dumps(self.manifest))

    def invoke(self, mode='success', more=()):
        env = self.env.copy()
        env['GUDA_TEST_MODE'] = mode
        result = subprocess.run([sys.executable, str(RUNNER), '--assembly', str(self.assembly),
                                 '--database', 'sample.flye.db', '--threads', '2',
                                 '--resources', str(self.resources), '--output', str(self.output),
                                 *more], cwd=self.root, env=env, text=True, capture_output=True)
        (self.root / ('last_' + mode + '.log')).write_text(result.stdout + result.stderr)
        return result

    def calls(self):
        return [json.loads(line) for line in self.calls_path.read_text().splitlines()] if self.calls_path.exists() else []

    def test_success_isolated_cache_and_originals_unchanged(self):
        result = self.invoke(more=['--ltrstruct', '--repeatmodeler-args=-srand 41'])
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        calls = self.calls()
        self.assertEqual([call['program'] for call in calls], ['famdb.py','BuildDatabase','RepeatModeler','RepeatClassifier','famdb.py'])
        self.assertTrue(all(call['home'] == self.env.get('HOME') for call in calls))
        modeler_call = next(call for call in calls if call['program'] == 'RepeatModeler')
        runtime = Path(modeler_call['executable']).parent
        self.assertNotEqual(runtime, self.install)
        self.assertEqual((runtime / 'Libraries').resolve(), self.resources / 'reference_cache')
        self.assertFalse(self.output in runtime.parents)
        for entrypoint in ['RepeatModeler','RepeatClassifier']:
            self.assertEqual(digest(runtime / entrypoint), digest(self.install / entrypoint))
        self.assertIn('-LTRStruct', modeler_call['args'])
        self.assertIn('41', modeler_call['args'])
        self.assertIn('#Unknown', (self.output / 'consensi.fa.classified').read_text())
        metadata = json.loads((self.output / 'runner.json').read_text())
        self.assertEqual(metadata['classified_family_count'], 2)
        self.assertEqual(metadata['status'], 'complete')
        for path, checksum in self.original_hashes.items():
            self.assertEqual(digest(Path(path)), checksum, path)

    def test_failed_famdb_preflight_stops_before_discovery(self):
        result = self.invoke('famdb_fail')
        self.assertEqual(result.returncode, 78)
        self.assertEqual([call['program'] for call in self.calls()], ['famdb.py'])
        self.assertIn('cannot read supplied data', (self.output / 'famdb_preflight.log').read_text())

    def test_wrong_actual_dfam_version_stops_before_discovery(self):
        result = self.invoke('version_mismatch')
        self.assertEqual(result.returncode, 78)
        self.assertEqual([call['program'] for call in self.calls()], ['famdb.py'])

    def test_missing_reference_index_stops_before_tool_calls(self):
        (self.resources / 'reference_cache/PROT-Dfam_4.0/repeatpeps.lib.pin').unlink()
        result = self.invoke()
        self.assertEqual(result.returncode, 78)
        self.assertEqual(self.calls(), [])

    def test_wrong_manifest_count_stops_before_tool_calls(self):
        self.manifest['protein_count'] = 2
        self.write_manifest()
        result = self.invoke()
        self.assertEqual(result.returncode, 78)
        self.assertEqual(self.calls(), [])

    def test_missing_completion_marker_stops_before_tool_calls(self):
        (self.resources / '.dfam_setup_done').unlink()
        result = self.invoke()
        self.assertEqual(result.returncode, 78)
        self.assertEqual(self.calls(), [])

    def test_zero_exit_missing_outputs_is_fatal_and_preserves_consensus(self):
        result = self.invoke('missing_outputs')
        self.assertEqual(result.returncode, 78)
        self.assertTrue((self.output / 'RM_test/consensi.fa').is_file())
        self.assertFalse((self.output / 'consensi.fa.classified').exists())
        self.assertIn('did not produce', result.stderr)

    def test_classifier_failure_cannot_hide_behind_modeler_zero_exit(self):
        result = self.invoke('classifier_fail')
        self.assertEqual(result.returncode, 78)
        self.assertIn('Classifier failed', (self.output / 'repeatmodeler.log').read_text())

    def test_raw_fasta_is_not_accepted_as_classified(self):
        result = self.invoke('unclassified')
        self.assertEqual(result.returncode, 78)
        self.assertIn('classification', result.stderr)
        self.assertFalse((self.output / 'consensi.fa.classified').exists())

    def test_truncated_classified_fasta_is_rejected(self):
        result = self.invoke('truncated')
        self.assertEqual(result.returncode, 78)
        self.assertIn('identifiers/lengths differ', result.stderr)

    def test_child_failure_status_and_full_log_are_retained(self):
        result = self.invoke('modeler_fail')
        self.assertEqual(result.returncode, 42)
        self.assertIn('RepeatModeler mock', (self.output / 'repeatmodeler.log').read_text())
        self.assertEqual(json.loads((self.output / 'runner.json').read_text())['exit_code'], 42)

    def test_existing_output_is_not_overwritten(self):
        first = self.invoke()
        self.assertEqual(first.returncode, 0, first.stderr)
        before = digest(self.output / 'consensi.fa.classified')
        result = self.invoke()
        self.assertEqual(result.returncode, 78)
        self.assertEqual(before, digest(self.output / 'consensi.fa.classified'))
        self.assertEqual(json.loads((self.output / 'runner.json').read_text())['status'], 'complete')

    def test_managed_configuration_cannot_be_overridden(self):
        result = self.invoke(more=['--repeatmodeler-args=-famdb_dir /wrong'])
        self.assertEqual(result.returncode, 78)
        self.assertEqual(self.calls(), [])


if __name__ == '__main__':
    unittest.main(verbosity=2)
