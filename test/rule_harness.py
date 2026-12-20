#!/usr/bin/env python3
"""Minimal rule-shell harness for oxo-flow-ampliseq behavioral tests.

Parses main.oxoflow (config + [[rules]] blocks), renders the declared shell
with placeholder values, and executes it in a fresh scratch workspace with
stub CLI binaries on PATH.  This lets tests execute the real workflow shell
bodies offline (default-off branches, QIIME2, SIDLE, readthrough, failure
injection and stale-output cleanup) without building any conda env.
"""
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
MAIN = os.path.join(REPO, "main.oxoflow")


def _strip_comment(value):
    out = []
    quote = False
    esc = False
    for ch in value:
        if esc:
            out.append(ch)
            esc = False
            continue
        if ch == "\\" and quote:
            out.append(ch)
            esc = True
            continue
        if ch == '"':
            quote = not quote
            out.append(ch)
            continue
        if ch == "#" and not quote:
            break
        out.append(ch)
    return "".join(out).strip()


def _parse_value(raw):
    raw = raw.strip()
    if raw.startswith('"') and raw.endswith('"') and len(raw) >= 2:
        return raw[1:-1].replace('\\"', '"').replace("\\\\", "\\")
    if raw == "true":
        return True
    if raw == "false":
        return False
    if re.match(r"^-?\d+$", raw):
        return int(raw)
    if re.match(r"^-?\d+\.\d+$", raw):
        return float(raw)
    return raw


def parse_config(text=None):
    if text is None:
        with open(MAIN, "r") as fh:
            text = fh.read()
    cfg = {}
    lines = text.splitlines()
    in_cfg = False
    for line in lines:
        if line.strip() == "[config]":
            in_cfg = True
            continue
        if in_cfg:
            if line.startswith("[") and line.strip() != "[config]":
                break
            s = line.strip()
            if not s or s.startswith("#") or "=" not in s:
                continue
            key, val = s.split("=", 1)
            cfg[key.strip()] = _parse_value(_strip_comment(val))
    cfg.setdefault("samples_list", ["S1", "S2"])
    return cfg


def _find_array(block, key):
    m = re.search(r"(?ms)^" + re.escape(key) + r" = \[(.*?)\]", block)
    if not m:
        return []
    raw = m.group(1)
    return [v.replace('\\"', '"') for v in re.findall(r'"((?:[^"\\]|\\.)*)"', raw)]


def _find_shell(block):
    m = re.search(r"(?ms)^shell = '''\n(.*?)\n'''\s*$", block)
    if m:
        return m.group(1)
    m = re.search(r'(?ms)^shell = """\n(.*?)\n"""\s*$', block)
    if m:
        return m.group(1)
    m = re.search(r'(?ms)^shell = "(.*?)"\s*$', block)
    if m:
        return m.group(1).replace('\\"', '"')
    m = re.search(r"(?ms)^shell = '(.*?)'\s*$", block)
    if m:
        return m.group(1)
    return ""


def _find_when(block):
    m = re.search(r'(?m)^when = "(.*)"\s*$', block)
    return m.group(1).replace('\\"', '"') if m else None


def load_rules(text=None):
    if text is None:
        with open(MAIN, "r") as fh:
            text = fh.read()
    lines = text.splitlines()
    blocks = []
    cur = None
    for line in lines:
        if line == "[[rules]]":
            if cur is not None:
                blocks.append("\n".join(cur))
            cur = [line]
        elif cur is not None:
            cur.append(line)
    if cur is not None:
        blocks.append("\n".join(cur))
    rules = {}
    for block in blocks:
        nm = re.search(r'(?m)^name = "([^"]+)"', block)
        if not nm:
            continue
        name = nm.group(1)
        expands = []
        em = re.search(r"(?ms)^expand_inputs = \[(.*?)\]", block)
        if em:
            for entry in re.finditer(
                r'\{[^{}]*pattern = "([^"]+)"[^{}]*variables = \{ (\w+) = "([^"]+)" \}[^{}]*\}',
                em.group(1),
            ):
                expands.append({
                    "pattern": entry.group(1),
                    "var": entry.group(2),
                    "source": entry.group(3),
                })
        tm = re.search(r"(?ms)^\[rules\.resources\].*?^threads = (\d+)", block)
        threads = int(tm.group(1)) if tm else 1
        sc = None
        sm = re.search(r'scatter = \{ variable = "(\w+)", values_from = "([^"]+)" \}', block)
        if sm:
            sc = (sm.group(1), sm.group(2))
        rules[name] = {
            "name": name,
            "when": _find_when(block),
            "shell": _find_shell(block),
            "input": _find_array(block, "input"),
            "output": _find_array(block, "output"),
            "expands": expands,
            "threads": threads,
            "scatter": sc,
        }
    return rules


def _scalar(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def expand_config(text, config):
    def repl(m):
        key = m.group(1)
        if key not in config:
            raise KeyError("unknown config key: " + key)
        val = config[key]
        return _scalar(val)
    return re.sub(r"\{config\.([A-Za-z0-9_]+)\}", repl, text)


def _variable_values(source, config):
    if source.startswith("config."):
        key = source[len("config."):]
        val = config.get(key, "")
        if isinstance(val, list):
            return [str(v) for v in val]
        return [v.strip() for v in str(val).split(",") if v.strip()]
    return [source]


def rule_io(rule, config, sample=None, region=None):
    def paths(items, include_expands):
        out = [expand_config(p, config) for p in items]
        if include_expands:
            for exp in rule["expands"]:
                for value in _variable_values(exp["source"], config):
                    pattern = expand_config(exp["pattern"], config)
                    out.append(pattern.replace("{" + exp["var"] + "}", value))
        if sample is not None:
            out = [p.replace("{sample}", sample) for p in out]
        if region is not None:
            out = [p.replace("{region}", region) for p in out]
        return out
    return paths(rule["input"], True), paths(rule["output"], False)


def render_rule(rule, config, sample=None, region=None, threads=None):
    inputs, outputs = rule_io(rule, config, sample=sample, region=region)

    def repl_input_idx(m):
        idx = int(m.group(1))
        if idx >= len(inputs):
            raise IndexError("input index out of range in %s: %d" % (rule["name"], idx))
        return inputs[idx]

    def repl_output_idx(m):
        idx = int(m.group(1))
        if idx >= len(outputs):
            raise IndexError("output index out of range in %s: %d" % (rule["name"], idx))
        return outputs[idx]

    shell = expand_config(rule["shell"], config)
    shell = re.sub(r"\{input\[(\d+)\]\}", repl_input_idx, shell)
    shell = re.sub(r"\{output\[(\d+)\]\}", repl_output_idx, shell)
    shell = shell.replace("{input}", " ".join(inputs))
    shell = shell.replace("{output}", " ".join(outputs))
    shell = shell.replace("{threads}", str(threads if threads is not None else rule["threads"]))
    if sample is not None:
        shell = shell.replace("{sample}", sample)
    if region is not None:
        shell = shell.replace("{region}", region)
    return shell, inputs, outputs


def new_workspace():
    root = tempfile.mkdtemp(prefix="oxo-ampliseq-rule-")
    for name in ("scripts", "assets", "test", "envs"):
        os.symlink(os.path.join(REPO, name), os.path.join(root, name))
    return root


def create_inputs(root, paths, contents=None):
    contents = contents or {}
    for path in paths:
        full = os.path.join(root, path)
        if os.path.exists(full):
            continue
        parent = os.path.dirname(full)
        if parent:
            os.makedirs(parent, exist_ok=True)
        if path in contents:
            data = contents[path]
        elif os.path.basename(path) in contents:
            data = contents[os.path.basename(path)]
        elif path.endswith(".fasta") or path.endswith(".fna"):
            data = ">ASV_1\nACGT\n>ASV_2\nACGT\n"
        elif path.endswith(".tsv"):
            data = "a\tb\n1\t2\n"
        else:
            data = "fixture\n"
        if isinstance(data, bytes):
            with open(full, "wb") as fh:
                fh.write(data)
        else:
            with open(full, "w") as fh:
                fh.write(data)


STUB_COMMON = r'''import os, sys, pathlib
LOG = os.environ.get("STUB_LOG")
def log(msg):
    if LOG:
        with open(LOG, "a") as fh:
            fh.write(msg + "\n")
def fail_if(cmd):
    needle = os.environ.get("STUB_FAIL_CMD", "")
    if needle and needle in cmd:
        sys.stderr.write("stub failure: " + needle + "\n")
        sys.exit(1)
def need_parent(path):
    p = pathlib.Path(path)
    par = p.parent
    if str(par) not in ("", ".") and not par.exists():
        sys.stderr.write("stub: missing parent directory for: " + str(path) + "\n")
        sys.exit(1)
def touch(path, text="STUB\n"):
    need_parent(path)
    pathlib.Path(path).write_text(text)
def mkdir(path):
    need_parent(path)
    pathlib.Path(path).mkdir(exist_ok=True)
'''

STUB_QIIME = STUB_COMMON + r'''
args = sys.argv[1:]
cmd = " ".join(args)
log("qiime " + cmd)
INPUT_OPTS = {
    "--i-table", "--i-taxonomy", "--i-sequences", "--i-reads",
    "--i-reference-reads", "--i-reference-taxonomy", "--i-classifier",
    "--i-kmer-map", "--i-regional-alignment", "--i-regional-table",
    "--i-database-map", "--i-database-summary", "--i-reconstruction-map",
    "--i-reconstruction-summary", "--i-aligned-sequences",
    "--i-representative-sequences", "--i-reference-database", "--i-pcoa",
    "--i-distance-matrix", "--i-alpha-diversity", "--i-data", "--i-phylogeny",
    "--i-alignment", "--input-path", "--m-metadata-file",
}
for i, a in enumerate(args):
    if a in INPUT_OPTS and i + 1 < len(args):
        p = args[i + 1]
        if not os.path.exists(p):
            sys.stderr.write("stub qiime: missing input for %s: %s (cmd: %s)\n" % (a, p, cmd))
            sys.exit(1)
fail_if("qiime " + cmd)
if len(args) >= 2 and args[0] == "tools" and args[1] == "export":
    def opt(name):
        for i, a in enumerate(args):
            if a == name and i + 1 < len(args):
                return args[i + 1]
        return None
    out = opt("--output-path")
    if out:
        mkdir(out)
        files = ["index.html", "distance-matrix.tsv", "feature-table.biom",
                 "sequences.fasta", "descriptive_stats.tsv",
                 "seven_number_summary.tsv", "taxonomy.tsv", "tree.nwk",
                 "dna-sequences.fasta", "alpha-rarefaction-shannon.tsv",
                 "alpha-rarefaction-observed-features.tsv",
                 "alpha-rarefaction-evenness.tsv", "alpha-rarefaction-faith-pd.tsv"]
        for fn in files:
            touch(os.path.join(out, fn), "STUB " + fn + "\n")
    sys.exit(0)
if "core-metrics-phylogenetic" in args:
    out = None
    for i, a in enumerate(args):
        if a == "--output-dir" and i + 1 < len(args):
            out = args[i + 1]
    if out:
        mkdir(out)
        for fn in ["bray_curtis_distance_matrix.qza", "jaccard_distance_matrix.qza",
                   "unweighted_unifrac_distance_matrix.qza", "weighted_unifrac_distance_matrix.qza",
                   "bray_curtis_pcoa_results.qza", "jaccard_pcoa_results.qza",
                   "unweighted_unifrac_pcoa_results.qza", "weighted_unifrac_pcoa_results.qza",
                   "faith_pd_vector.qza", "observed_features_vector.qza",
                   "shannon_vector.qza", "evenness_vector.qza"]:
            touch(os.path.join(out, fn))
    sys.exit(0)
i = 0
while i < len(args):
    a = args[i]
    if a == "--output-dir" and i + 1 < len(args):
        mkdir(args[i + 1])
        i += 2
        continue
    if (a.startswith("--o-") or a == "--output-path") and i + 1 < len(args):
        touch(args[i + 1])
        i += 2
        continue
    i += 1
sys.exit(0)
'''

STUB_BIOM = STUB_COMMON + r'''
args = sys.argv[1:]
log("biom " + " ".join(args))
fail_if("biom " + " ".join(args))
inp = None
out = None
for i, a in enumerate(args):
    if a == "-i" and i + 1 < len(args):
        inp = args[i + 1]
    if a == "-o" and i + 1 < len(args):
        out = args[i + 1]
if inp and not os.path.exists(inp):
    sys.stderr.write("stub biom: missing input: " + inp + "\n")
    sys.exit(1)
if out:
    if "--to-tsv" in args:
        rows = os.environ.get("STUB_BIOM_ROWS", "2")
        body = "# Constructed from biom file\n#OTU ID\tS1\tS2\nASV_1\t5\t6\n"
        if rows != "1":
            body += "ASV_2\t3\t4\n"
        touch(out, body)
    else:
        touch(out, "STUB-BIOM\n")
sys.exit(0)
'''

STUB_RSCRIPT = STUB_COMMON + r'''
args = sys.argv[1:]
script = args[0] if args else ""
rest = args[1:]
log("Rscript " + " ".join(args))
fail_if("Rscript " + " ".join(args))
if script != "-" and not os.path.exists(script):
    sys.stderr.write("stub Rscript: missing script: " + script + "\n")
    sys.exit(1)
base = os.path.basename(script)
if script == "-":
    data = sys.stdin.read()
    rstdin = os.environ.get("STUB_RSTDIN")
    if rstdin:
        with open(rstdin, "a") as fh:
            fh.write(data)
    if "rmarkdown::render" in data:
        touch("summary_report.html", "<html>STUB</html>\n")
    sys.exit(0)
if base == "parse_dada2_taxonomy.r":
    out = rest[1] if len(rest) > 1 else rest[0]
    touch(out, "ASV_1\tBacteria;Bacilli;Firmicutes;Bacilli;Lactobacillales;Bacillaceae;Bacillus;Bacillus subtilis\n")
elif base in ("metadata_all.r", "metadata_pairwise.r"):
    sys.stdout.write("group")
elif base == "ancombc_volcanoplot.r":
    prefix = rest[-1] if rest else ""
    touch(prefix + "group.volcano_plot.svg", "<svg/>\n")
    touch(prefix + "group.volcano_plot.tsv", "id\tlfc\n")
elif base == "sidle_filttax.R":
    if len(rest) >= 4:
        touch(rest[2])
        touch(rest[3])
elif base == "dada2_assign_taxonomy.R":
    if len(rest) != 9:
        sys.stderr.write("stub assign: expected 9 args, got %d\n" % len(rest))
        sys.exit(2)
    fasta, outdir = rest[0], rest[8]
    base_name = os.path.basename(fasta)
    if base_name.endswith(".fasta"):
        base_name = base_name[:-6]
    chunk_n = 0
    ids = []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].strip())
    out = os.path.join(outdir, base_name + rest[2] + ".tsv")
    need_parent(out)
    with open(out, "w") as fh:
        fh.write("ASV_ID\tDomain\tSpecies\tconfidence\tsequence\n")
        for aid in ids:
            fh.write("%s\tBacteria\tSpecies %s\t99\tITS\n" % (aid, aid))
    touch(os.path.join(outdir, base_name + rest[2] + ".rds"), "STUB-RDS\n")
elif base == "dada2_add_species.R":
    if len(rest) != 7:
        sys.stderr.write("stub add_species: expected 7 args, got %d\n" % len(rest))
        sys.exit(2)
    rds, outdir = rest[0], rest[6]
    base_name = os.path.basename(rds)
    if base_name.endswith(".rds"):
        base_name = base_name[:-4]
    fasta = os.path.join(outdir, base_name.split(".")[0] + ".fasta")
    ids = []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].strip())
    out = os.path.join(outdir, base_name + ".species.tsv")
    need_parent(out)
    with open(out, "w") as fh:
        fh.write("ASV_ID\tDomain\tSpecies\tconfidence\n")
        for aid in ids:
            fh.write("%s\tBacteria\tSpecies %s\t99\n" % (aid, aid))
elif base == "filter_len.R":
    touch("ASV_seqs.len.fasta", ">ASV_1\nACGT\n")
    touch("ASV_table.len.tsv", "ASV_ID\tS1\nASV_1\t1\n")
    touch("ASV_len_orig.tsv", "Length\tCounts\n50\t1\n")
    touch("ASV_len_filt.tsv", "Length\tCounts\n50\t1\n")
    touch("stats.len.tsv", "lenfilter_input\tlenfilter_output\tsample\n1\t1\tS1\n")
elif base in ("phyloseq.R", "treesummarizedexperiment.R"):
    prefix = rest[0] if rest else "out"
    suffix = "_phyloseq.rds" if base == "phyloseq.R" else "_TreeSummarizedExperiment.rds"
    touch(prefix + suffix, "STUB-RDS\n")
elif base == "add_full_sequence_to_taxfile.R":
    if len(rest) < 3:
        sys.stderr.write("stub add_full_sequence: expected 3 args\n")
        sys.exit(2)
    tax_path, fasta_path, out_path = rest[0], rest[1], rest[2]
    if not os.path.exists(tax_path):
        sys.stderr.write("stub add_full_sequence: missing tax: " + tax_path + "\n")
        sys.exit(1)
    seqs = {}
    order = []
    cur = None
    with open(fasta_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                cur = line[1:].strip()
                seqs[cur] = ""
                order.append(cur)
            elif cur is not None:
                seqs[cur] += line
    with open(tax_path) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip()]
    hdr = lines[0].split("\t")
    rows = [l.split("\t") for l in lines[1:]]
    tax_ids = [r[0] for r in rows]
    idx = {r[0]: r for r in rows}
    out_cols = [c for c in hdr if c != "sequence"] + ["sequence"]
    out_ids = tax_ids + [i for i in order if i not in set(tax_ids)]
    need_parent(out_path)
    with open(out_path, "w") as fh:
        fh.write("\t".join(out_cols) + "\n")
        for aid in out_ids:
            row = idx.get(aid, [aid] + [""] * (len(hdr) - 1))
            vals = []
            for c in out_cols:
                if c == "sequence":
                    vals.append(seqs.get(aid, ""))
                else:
                    vals.append(row[hdr.index(c)] if c in hdr else "")
            fh.write("\t".join(vals) + "\n")
sys.exit(0)
'''

STUB_PYTHON = STUB_COMMON + r'''
args = sys.argv[1:]
script = args[0] if args else ""
log("python3 " + " ".join(args))
fail_if("python3 " + " ".join(args))
base = os.path.basename(script)
if base == "count_table_minmax_reads.py":
    sys.stdout.write("2000")
elif base == "revcomp.py":
    seq = args[1] if len(args) > 1 else ""
    comp = {"A": "T", "T": "A", "U": "A", "G": "C", "C": "G",
            "Y": "R", "R": "Y", "S": "S", "W": "W", "K": "M", "M": "K",
            "B": "V", "D": "H", "H": "D", "V": "B", "N": "N"}
    sys.stdout.write("".join(comp.get(b, "X") for b in seq.upper()[::-1]))
elif base == "trunclen.py":
    sys.stdout.write("123")
else:
    sys.stderr.write("stub python3 unknown script: " + script + "\n")
    sys.exit(2)
sys.exit(0)
'''

STUB_CUTADAPT = STUB_COMMON + r'''
args = sys.argv[1:]
log("cutadapt " + " ".join(args))
fail_if("cutadapt " + " ".join(args))
out = None
pair = None
i = 0
while i < len(args):
    if args[i] == "-o" and i + 1 < len(args):
        out = args[i + 1]; i += 2; continue
    if args[i] == "-p" and i + 1 < len(args):
        pair = args[i + 1]; i += 2; continue
    i += 1
if out:
    touch(out, "CUTADAPT-OUT\n")
if pair:
    touch(pair, "CUTADAPT-PAIR\n")
sys.exit(0)
'''

STUB_CURL = STUB_COMMON + r'''
args = sys.argv[1:]
log("curl " + " ".join(args))
fail_if("curl " + " ".join(args))
out = None
for i, a in enumerate(args):
    if a == "-o" and i + 1 < len(args):
        out = args[i + 1]
if out:
    touch(out, "STUB-QZA\n")
sys.exit(0)
'''

STUB_UNZIP = STUB_COMMON + r'''
args = sys.argv[1:]
log("unzip " + " ".join(args))
fail_if("unzip " + " ".join(args))
target = None
for a in args:
    if not a.startswith("-"):
        target = a
        break
if target:
    base = os.path.basename(target)
    if base.endswith(".qza"):
        base = base[:-4]
    data_dir = pathlib.Path(base) / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    touch(os.path.join(base, "data", "taxonomy.tsv"), "X\tBacteria\n")
    touch(os.path.join(base, "data", "dna-sequences.fasta"), ">X\nACGT\n")
sys.exit(0)
'''

STUB_MULTIQC = STUB_COMMON + r'''
args = sys.argv[1:]
log("multiqc " + " ".join(args))
fail_if("multiqc " + " ".join(args))
if not os.path.exists("multiqc_config.yml"):
    sys.stderr.write("stub multiqc: missing multiqc_config.yml in cwd\n")
    sys.exit(2)
os.makedirs("multiqc_data", exist_ok=True)
touch("multiqc_data/multiqc_data.json", "{\"stub\": true}\n")
os.makedirs("multiqc_plots", exist_ok=True)
touch("multiqc_plots/stub.svg", "<svg/>\n")
touch("multiqc_report.html", "<html>STUB</html>\n")
sys.exit(0)
'''

STUBS = {
    "qiime": STUB_QIIME,
    "biom": STUB_BIOM,
    "Rscript": STUB_RSCRIPT,
    "python3": STUB_PYTHON,
    "cutadapt": STUB_CUTADAPT,
    "curl": STUB_CURL,
    "unzip": STUB_UNZIP,
    "multiqc": STUB_MULTIQC,
}


def install_stubs(bin_dir):
    os.makedirs(bin_dir, exist_ok=True)
    shebang = "#!" + sys.executable + "\n"
    for name, body in STUBS.items():
        path = os.path.join(bin_dir, name)
        with open(path, "w") as fh:
            fh.write(shebang + body)
        os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)


def run_shell(shell, root, log_path=None, fail_cmd=None, extra_env=None, timeout=60):
    bin_dir = os.path.join(root, ".stubbin")
    if not os.path.isdir(bin_dir):
        install_stubs(bin_dir)
    env = dict(os.environ)
    env["PATH"] = bin_dir + os.pathsep + env.get("PATH", "")
    env.pop("STUB_LOG", None)
    env.pop("STUB_FAIL_CMD", None)
    env.pop("STUB_RSTDIN", None)
    if log_path:
        env["STUB_LOG"] = log_path
    if fail_cmd:
        env["STUB_FAIL_CMD"] = fail_cmd
    if extra_env:
        env.update(extra_env)
    proc = subprocess.Popen(
        ["bash", "-c", shell], cwd=root, env=env,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    )
    out, err = proc.communicate(timeout=timeout)
    return proc.returncode, out.decode("utf-8", "replace"), err.decode("utf-8", "replace")
