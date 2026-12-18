#!/usr/bin/env python3
"""Executed tests for ampliseq workflow rule shells (core branches).

Runs the real shell bodies extracted from main.oxoflow in a fresh scratch
directory with boundary stubs for cutadapt / python3 / Rscript.  Covers:
- readthrough trunclen=0 placeholders and filtntrim/cutadapt branches,
- explicit current-sample inputs for dada2_denoising (stale file excluded),
- summary_report truncation args and expand_inputs handling,
- failure/stale cleanup assertions.
"""
import copy
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import rule_harness as harness  # noqa: E402


def revcomp(seq):
    comp = {"A": "T", "T": "A", "U": "A", "G": "C", "C": "G",
            "Y": "R", "R": "Y", "S": "S", "W": "W", "K": "M", "M": "K",
            "B": "V", "D": "H", "H": "D", "V": "B", "N": "N"}
    return "".join(comp.get(b, "X") for b in seq.upper()[::-1])


class RuleShellTests(unittest.TestCase):
    def setUp(self):
        self.cfg = harness.parse_config()
        self.rules = harness.load_rules()

    def _cfg(self, **overrides):
        cfg = copy.deepcopy(self.cfg)
        cfg.update(overrides)
        return cfg

    def run_rule(self, name, cfg=None, instance=None, contents=None, fail_cmd=None,
                 extra_env=None, workspace_files=None):
        cfg = cfg or self.cfg
        rule = self.rules[name]
        sample = instance.get("sample") if instance else None
        region = instance.get("region") if instance else None
        shell, inputs, outputs = harness.render_rule(rule, cfg, sample=sample, region=region)
        root = harness.new_workspace()
        self.addCleanup(shutil.rmtree, root)
        for path, data in (workspace_files or {}).items():
            full = os.path.join(root, path)
            os.makedirs(os.path.dirname(full), exist_ok=True)
            with open(full, "w") as fh:
                fh.write(data)
        harness.create_inputs(root, inputs, contents)
        log_path = os.path.join(root, "stub.log")
        open(log_path, "w").close()
        rc, out, err = harness.run_shell(
            shell, root, log_path=log_path, fail_cmd=fail_cmd, extra_env=extra_env
        )
        with open(log_path) as fh:
            log = fh.read()
        return {
            "root": root, "shell": shell, "inputs": inputs, "outputs": outputs,
            "rc": rc, "out": out, "err": err, "log": log,
        }

    def read_output(self, res, rel):
        with open(os.path.join(res["root"], rel)) as fh:
            return fh.read()

    def test_readthrough_trunclen_and_filtntrim(self):
        rt_cfg = self._cfg(
            illumina_pe_readthrough=True,
            primer_fwd="GTGCCAGCMGCCGCGGTAA",
            primer_rev="GGACTACNVGGGTWTCTAAT",
        )
        for name, input_path in (
            ("trunclen_fw", "intermediates/dada2/QC/FW_qual_stats.tsv"),
            ("trunclen_rv", "intermediates/dada2/QC/RV_qual_stats.tsv"),
        ):
            res = self.run_rule(name, cfg=rt_cfg)
            self.assertEqual(res["rc"], 0, res["err"])
            self.assertEqual(self.read_output(res, res["outputs"][0]).strip(), "0")
            self.assertEqual(res["log"].strip(), "")
            # default path still computes a value
            res2 = self.run_rule(name, cfg=self.cfg)
            self.assertEqual(res2["rc"], 0, res2["err"])
            self.assertEqual(self.read_output(res2, res2["outputs"][0]).strip(), "123")
            self.assertIn("python3 scripts/trunclen.py", res2["log"])
            # failure removes pre-existing stale output and exits non-zero
            stale = os.path.join(res2["root"], res2["outputs"][0])
            with open(stale, "w") as fh:
                fh.write("999")
            res3 = self.run_rule(name, cfg=self.cfg, fail_cmd="trunclen.py")
            self.assertNotEqual(res3["rc"], 0)
            self.assertFalse(os.path.exists(os.path.join(res3["root"], res3["outputs"][0])))

        # filtntrim consumes declared trunclen inputs and forces 0 on readthrough
        contents = {
            "intermediates/dada2/trunclenf.txt": "253\n",
            "intermediates/dada2/trunclenr.txt": "150\n",
        }
        res = self.run_rule("dada2_filtntrim", instance={"sample": "S1"}, contents=contents)
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn(" 253 150 ", res["log"])
        rt_contents = {
            "intermediates/dada2/trunclenf.txt": "0\n",
            "intermediates/dada2/trunclenr.txt": "0\n",
        }
        res = self.run_rule("dada2_filtntrim", cfg=rt_cfg, instance={"sample": "S1"},
                            contents=rt_contents)
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertIn(" 0 0 ", res["log"])
        bad_contents = {
            "intermediates/dada2/trunclenf.txt": "abc\n",
            "intermediates/dada2/trunclenr.txt": "150\n",
        }
        res = self.run_rule("dada2_filtntrim", instance={"sample": "S1"}, contents=bad_contents)
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("non-numeric trunclen", res["err"])

    def test_cutadapt_readthrough_branch(self):
        rt_cfg = self._cfg(
            illumina_pe_readthrough=True,
            primer_fwd="GTGCCAGCMGCCGCGGTAA",
            primer_rev="GGACTACNVGGGTWTCTAAT",
        )
        res = self.run_rule("cutadapt", cfg=rt_cfg, instance={"sample": "S1"})
        self.assertEqual(res["rc"], 0, res["err"])
        lines = [l for l in res["log"].splitlines() if l.startswith("cutadapt ")]
        self.assertEqual(len(lines), 2, lines)
        self.assertIn("--discard-untrimmed", lines[0])
        self.assertIn("-g GTGCCAGCMGCCGCGGTAA", lines[0])
        self.assertNotIn("--discard-untrimmed", lines[1])
        self.assertIn("-a " + revcomp("GGACTACNVGGGTWTCTAAT"), lines[1])
        self.assertIn("-A " + revcomp("GTGCCAGCMGCCGCGGTAA"), lines[1])
        for rel in res["outputs"]:
            self.assertTrue(os.path.exists(os.path.join(res["root"], rel)), rel)
        self.assertIn("CUTADAPT-OUT", self.read_output(res, res["outputs"][0]))

        # default (no primers): no --discard-untrimmed, one cutadapt pass
        res = self.run_rule("cutadapt", cfg=self.cfg, instance={"sample": "S1"})
        self.assertEqual(res["rc"], 0, res["err"])
        lines = [l for l in res["log"].splitlines() if l.startswith("cutadapt ")]
        self.assertEqual(len(lines), 1)
        self.assertNotIn("--discard-untrimmed", lines[0])

        # readthrough with empty primers fails closed before running cutadapt
        res = self.run_rule("cutadapt", cfg=self._cfg(illumina_pe_readthrough=True),
                            instance={"sample": "S1"})
        self.assertNotEqual(res["rc"], 0)
        self.assertIn("requires non-empty primer_fwd", res["err"])
        self.assertNotIn("cutadapt ", res["log"])

    def test_denoising_explicit_inputs_and_consensus_args(self):
        res = self.run_rule("dada2_denoising")
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertNotIn("*_1.filt.fastq.gz", res["shell"])
        rlines = [l for l in res["log"].splitlines() if l.startswith("Rscript ")]
        self.assertEqual(len(rlines), 1)
        rline = rlines[0]
        for cur in ("S1_1.filt.fastq.gz", "S1_2.filt.fastq.gz",
                    "S2_1.filt.fastq.gz", "S2_2.filt.fastq.gz"):
            self.assertIn(cur, rline)
        self.assertNotIn("S9_", rline)
        self.assertNotIn("fixtures", rline)
        self.assertIn(" merge pooled ", rline)

        consensus = self._cfg(mergepairs_strategy="consensus", seed=777)
        res = self.run_rule("dada2_denoising", cfg=consensus)
        self.assertEqual(res["rc"], 0, res["err"])
        rline = [l for l in res["log"].splitlines() if l.startswith("Rscript ")][0]
        self.assertIn(" 777 Auto 10 consensus pooled 1 -2 -4 12 0 0.001 ", rline)

        # stale sibling file present on disk must not be passed by the shell
        res = self.run_rule("dada2_denoising", workspace_files={
            "intermediates/dada2/S9_1.filt.fastq.gz": "stale",
            "intermediates/dada2/S9_2.filt.fastq.gz": "stale",
        })
        rline = [l for l in res["log"].splitlines() if l.startswith("Rscript ")][0]
        self.assertNotIn("S9_", rline)

    def test_summary_report_readthrough_and_args_input(self):
        contents = {
            "results/dada2/args/S1.filterAndTrim.args.txt": "ARGS_S1\n",
            "results/dada2/args/S2.filterAndTrim.args.txt": "ARGS_S2\n",
            "results/dada2/ASV_seqs.fasta": ">A1\nACGT\n",
        }
        trunclen_files = {
            "intermediates/dada2/trunclenf.txt": "253\n",
            "intermediates/dada2/trunclenr.txt": "150\n",
        }
        rstdin = os.path.join(tempfile.mkdtemp(prefix="oxo-rstdin-"), "stdin.txt")
        self.addCleanup(lambda: shutil.rmtree(os.path.dirname(rstdin), ignore_errors=True))
        res = self.run_rule("summary_report", contents=contents,
                            workspace_files=trunclen_files,
                            extra_env={"STUB_RSTDIN": rstdin})
        self.assertEqual(res["rc"], 0, res["err"])
        self.assertTrue(os.path.exists(os.path.join(res["root"], res["outputs"][0])))
        with open(rstdin) as fh:
            body = fh.read()
        self.assertIn("trunclenf='253'", body)
        self.assertIn("trunclenr='150'", body)
        self.assertIn("trunc_qmin=25", body)
        args_copied = self.read_output(res, "work/summary_report/filterAndTrim.args.txt")
        self.assertEqual(args_copied, "ARGS_S1\n")
        self.assertNotIn("{input", res["shell"])

        # readthrough: truncation params are reported as null, not auto values
        rt_cfg = self._cfg(illumina_pe_readthrough=True)
        rt_files = {
            "intermediates/dada2/trunclenf.txt": "0\n",
            "intermediates/dada2/trunclenr.txt": "0\n",
        }
        os.remove(rstdin)
        res_rt = self.run_rule("summary_report", cfg=rt_cfg, contents=contents,
                               workspace_files=rt_files,
                               extra_env={"STUB_RSTDIN": rstdin})
        self.assertEqual(res_rt["rc"], 0, res_rt["err"])
        with open(rstdin) as fh:
            body = fh.read()
        self.assertIn("trunclenf='null'", body)
        self.assertIn("trunclenr='null'", body)
        self.assertNotIn("trunc_qmin=", body)

        # failure removes stale report output and fails closed
        res_fail = self.run_rule(
            "summary_report", contents=contents, fail_cmd="Rscript",
            workspace_files={"results/summary_report/summary_report.html": "STALE\n"},
        )
        self.assertNotEqual(res_fail["rc"], 0)
        self.assertFalse(os.path.exists(os.path.join(res_fail["root"], res_fail["outputs"][0])))


if __name__ == "__main__":
    unittest.main()
