#!/usr/bin/env bash
# Assemble the download tree for alpha testers: model files, checksums and an
# index page. Model files are hard-linked from data/, so the tree is a fixed
# snapshot. The tree holds nothing else of the project.
# Usage: hosting/build_tree.sh VERSION      (for example 0.1.1)
set -euo pipefail
version="$1"
root="$(cd "$(dirname "$0")/.." && pwd)"
models="$(readlink -f "$root/data/models")"
head_dir="$(readlink -f "$root/data/train/models/head-v2-drop")"
published="$(readlink -f "$root/work")/published"
out="$published/v$version"
mkdir -p "$out"

link() {  # SOURCE NAME: hard link, or copy across file systems
    [[ -e "$out/$2" ]] && return
    ln "$1" "$out/$2" 2>/dev/null || cp "$1" "$out/$2"
}
link "$models/student-esm35.sesp" student-esm35.sesp
link "$models/student-esm35.sesp.params" student-esm35.sesp.params
link "$models/teacher-esm650.sesp" teacher-esm650.sesp
[[ -e "$out/teacher-head-v2.tar.gz" ]] || tar -C "$head_dir/.." --owner=0 --group=0 \
    --mtime='2026-11-16 00:00:00' -czf "$out/teacher-head-v2.tar.gz" \
    head-v2-drop/head.json head-v2-drop/head.pt

files=(student-esm35.sesp student-esm35.sesp.params teacher-esm650.sesp teacher-head-v2.tar.gz)
(cd "$out" && sha256sum "${files[@]}" > SHA256SUMS)

size() { numfmt --to=iec-i --suffix=B --format='%.1f' "$(stat -c %s "$out/$1")"; }
sum() { grep " $1\$" "$out/SHA256SUMS" | cut -d' ' -f1; }
row() {  # NAME PURPOSE
    printf '<tr><td><a href="%s">%s</a></td><td class="num">%s</td><td>%s</td><td class="sum">%s</td></tr>\n' \
        "$1" "$1" "$(size "$1")" "$2" "$(sum "$1")"
}
{
cat <<HTML
<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex, nofollow">
<title>supalign $version model files</title>
<style>
:root { --text: #1c1c1c; --muted: #5c5c5c; --line: #d6d6d6; --panel: #f4f4f4; --bg: #ffffff; }
@media (prefers-color-scheme: dark) {
  :root { --text: #ececec; --muted: #a8a8a8; --line: #3d3d3d; --panel: #232323; --bg: #151515; }
}
body { margin: 0 auto; padding: 2rem 1rem 3rem; max-width: 56rem; background: var(--bg); color: var(--text);
  font: 16px/1.5 system-ui, -apple-system, "Segoe UI", sans-serif; }
h1 { font-size: 1.5rem; margin: 0 0 .25rem; }
h2 { font-size: 1.1rem; margin: 2rem 0 .5rem; }
p, li { max-width: 46rem; }
.lead { color: var(--muted); margin-top: 0; }
.scroll { overflow-x: auto; }
table { border-collapse: collapse; width: 100%; font-size: .95rem; }
th, td { text-align: left; padding: .45rem .6rem; border-bottom: 1px solid var(--line); vertical-align: top; }
th { color: var(--muted); font-weight: 600; }
.num { white-space: nowrap; }
.sum { font: .72rem/1.4 ui-monospace, SFMono-Regular, Menlo, monospace; word-break: break-all; color: var(--muted); }
pre { background: var(--panel); border: 1px solid var(--line); border-radius: 6px; padding: .8rem 1rem; overflow-x: auto;
  font: .85rem/1.5 ui-monospace, SFMono-Regular, Menlo, monospace; }
code { font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: .9em; }
a { color: inherit; }
</style>
</head>
<body>
<h1>supalign $version model files</h1>
<p class="lead">Downloads for alpha testers. supalign is a protein multiple sequence aligner; the code is in a private repository.</p>

<h2>Files</h2>
<div class="scroll">
<table>
<thead><tr><th>File</th><th>Size</th><th>Needed for</th><th>SHA-256</th></tr></thead>
<tbody>
HTML
row student-esm35.sesp "Student mode on CPU (distilled ESM-2 35M)"
row student-esm35.sesp.params "Pair-model settings of the student; keep it beside the model file"
row teacher-head-v2.tar.gz "Teacher mode with the GPU server (the head; ESM-2 650M itself comes from its public source)"
row teacher-esm650.sesp "Teacher mode on CPU inside the binary (ESM-2 650M with the head)"
row SHA256SUMS "Checksums of the four files above"
cat <<HTML
</tbody>
</table>
</div>

<h2>Download and check</h2>
<p>All files need the login that you received (user <code>alpha</code>). <code>curl</code> asks for the password; <code>-C -</code> resumes a broken download.</p>
<pre>base=https://supalign.newlineages.com
mkdir -p models &amp;&amp; cd models
for f in SHA256SUMS student-esm35.sesp student-esm35.sesp.params; do
    curl --fail -C - -u alpha -O "\$base/\$f"
done
sha256sum --check --ignore-missing SHA256SUMS</pre>
<p>With the repository checked out, <code>bash bin/fetch_models.sh student models</code> does the same; <code>head</code>, <code>teacher</code> and <code>all</code> select the other files.</p>

<h2>Use</h2>
<pre># student model on CPU
supalign in.fasta out.afa --threads 8 --model models/student-esm35.sesp

# without a model no download is needed
supalign in.fasta out.afa --threads 8</pre>
<p>The file <code>student-esm35.sesp.params</code> is read automatically when it lies beside the model. The teacher modes are described in the README of the repository, section "Models".</p>

<h2>Notes for testers</h2>
<ul>
<li>This is version $version, an alpha release. Please report the command, the input size and the output of <code>supalign --version</code> with any problem.</li>
<li>The models derive from ESM-2 (Meta AI) and were trained on CATH domain pairs and Swiss-Prot sequences. They are shared for testing only; no license for redistribution has been set yet.</li>
</ul>
</body>
</html>
HTML
} > "$out/index.html"

ln -sfn "v$version" "$published/current"
echo "tree: $out"
ls -la "$out" | awk 'NR>1 {print $5, $9}'
