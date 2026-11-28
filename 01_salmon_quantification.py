# =====================================================================
# STEP 2a: Re-quantify Batch 2 (PRJNA824648, 17 samples) with Salmon
#          against the Ensembl Plants B. juncea transcriptome
#          (ASM1870372v1 / GCA_018703725.1 -- same assembly as the gene IDs)
#
# Runs on Google Colab (saves to Drive) OR on any Linux Jupyter server such
# as Kubeflow (saves to ~/B_juncea_Final_Project/).
#
# ORDER = 'forward'  -> samples 1..17   (use on Colab)
# ORDER = 'reverse'  -> samples 17..1   (use on the second machine)
# Both skip samples that are already finished in THEIR output folder.
# When the two machines meet, stop both, copy the second machine's
# 05_Salmon_Batch2/SRR... folders into the Drive folder, and run this cell
# once more on Colab: it skips everything and builds the gene matrix.
# =====================================================================
# >>> EACH PERSON CHANGES ONLY THIS LINE <<<  (sample numbers 1..17)
MY_SAMPLES = []                    # [] = all 17 samples; or e.g. [1,2,3] to split work across machines
ORDER   = 'forward'
N_PAIRS = 5_000_000           # read pairs per sample (enough for gene-level WGCNA) - keep same for everyone

import os, re, glob, gzip, json, shutil, subprocess, tarfile, threading, time
import pandas as pd, requests

# ---------------- paths (Colab vs. other server) ---------------------
ON_COLAB = os.path.exists('/content/drive/MyDrive')
BASE = ('/content/drive/MyDrive/B_juncea_Final_Project/' if ON_COLAB
        else os.path.expanduser('~/B_juncea_Final_Project/'))
WORK = '/content/' if ON_COLAB else os.path.expanduser('~/work_salmon/')
SALDIR, REFDIR = BASE + '05_Salmon_Batch2/', BASE + 'Reference_Ensembl/'
TMP, IDX = WORK + 'tmp_reads/', WORK + 'salmon_idx'
for d in [SALDIR, REFDIR, TMP, BASE + '06_Count_Matrix/']: os.makedirs(d, exist_ok=True)

def usable_cpus():
    for qf, pf in [('/sys/fs/cgroup/cpu.max', None),
                   ('/sys/fs/cgroup/cpu/cpu.cfs_quota_us', '/sys/fs/cgroup/cpu/cpu.cfs_period_us')]:
        try:
            if pf is None:
                q, p = open(qf).read().split()
            else:
                q, p = open(qf).read().strip(), open(pf).read().strip()
            if q not in ('max', '-1'): return max(1, int(int(q) / int(p)))
        except Exception:
            pass
    return os.cpu_count() or 2
THREADS = min(usable_cpus(), 16)
print(f'Running on {"Colab" if ON_COLAB else "server"} | threads={THREADS} | order={ORDER}')
print('Output folder:', SALDIR)

SAMPLES = {  # SRR -> sample title (NCBI)
 'SRR18713370':'P15-A','SRR18713371':'E45-C','SRR18713372':'E45-B','SRR18713373':'E45-A',
 'SRR18713374':'E30-C','SRR18713375':'E30-B','SRR18713376':'E30-A','SRR18713377':'E15-C',
 'SRR18713378':'P45-C','SRR18713379':'P45-B','SRR18713380':'P45-A','SRR18713381':'P30-C',
 'SRR18713382':'P30-A','SRR18713383':'P15-C','SRR18713384':'P15-B','SRR18713385':'E15-B',
 'SRR18713386':'E15-A'}

def sh(cmd):
    print('$', cmd[:160], flush=True)
    if subprocess.run(cmd, shell=True).returncode != 0:
        raise RuntimeError(f'Command failed: {cmd[:160]}')

def download(url, dst):
    """Plain-Python download (works where wget/curl are missing)."""
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(dst + '.part', 'wb') as f:
            for chunk in r.iter_content(8 << 20): f.write(chunk)
    os.replace(dst + '.part', dst)

# ---------------- 1. Tools: Salmon + SRA toolkit ---------------------
def find_salmon():
    for p in glob.glob(WORK + 'salmon-*/bin/salmon') + [shutil.which('salmon') or '']:
        if p and subprocess.run(f'{p} --version', shell=True).returncode == 0:
            return p
SALMON = find_salmon()
if SALMON is None:
    tgz = WORK + 'salmon.tar.gz'
    download('https://github.com/COMBINE-lab/salmon/releases/download/v1.10.0/'
             'salmon-1.10.0_linux_x86_64.tar.gz', tgz)
    tarfile.open(tgz).extractall(WORK); SALMON = find_salmon()
if SALMON is None: raise SystemExit('Salmon not available - send me the output.')
print('Salmon:', SALMON)

FQD = (glob.glob(WORK + 'sratoolkit*/bin/fastq-dump') or [None])[0]
if FQD is None:
    tgz = WORK + 'sratk.tar.gz'
    download('https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.1.1/sratoolkit.3.1.1-ubuntu64.tar.gz', tgz)
    tarfile.open(tgz).extractall(WORK)
    FQD = glob.glob(WORK + 'sratoolkit*/bin/fastq-dump')[0]
print('fastq-dump:', FQD)

# ---------------- 2. Transcriptome + tx2gene -------------------------
cdna = glob.glob(REFDIR + '*.cdna.all.fa.gz')
if not cdna:
    FTP = 'https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/brassica_juncea/cdna/'
    fname = re.findall(r'href="([^"]+\.cdna\.all\.fa\.gz)"', requests.get(FTP, timeout=120).text)[0]
    download(FTP + fname, REFDIR + fname); cdna = [REFDIR + fname]
CDNA = cdna[0]
tx2gene = {}
with gzip.open(CDNA, 'rt') as f:
    for line in f:
        if line.startswith('>'):
            m = re.search(r'gene:(\S+)', line)
            tx2gene[line[1:].split()[0]] = m.group(1) if m else line[1:].split()[0]
tx2gene = pd.Series(tx2gene, name='gene_id')
print(f'Transcripts: {len(tx2gene)} | genes: {tx2gene.nunique()}')

# ---------------- 3. Salmon index ------------------------------------
IDX_TAR = REFDIR + 'salmon_idx.tar'
if not os.path.exists(IDX + '/versionInfo.json'):
    if os.path.exists(IDX_TAR):
        tarfile.open(IDX_TAR).extractall(WORK)
    else:
        t = time.time()
        sh(f'{SALMON} index -t "{CDNA}" -i {IDX} -k 31 -p {THREADS}')
        print(f'Index built in {(time.time()-t)/60:.1f} min')
        if ON_COLAB:
            with tarfile.open(IDX_TAR, 'w') as tf: tf.add(IDX, arcname='salmon_idx')

# ---------------- 4. Per-sample: download -> extract -> Salmon -------
S3 = 'https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}'
order = list(SAMPLES.items())
if ORDER == 'reverse': order = order[::-1]
pending = [(list(SAMPLES).index(s) + 1, s, t) for s, t in order
           if not os.path.exists(SALDIR + s + '/quant.sf')
           and (not MY_SAMPLES or list(SAMPLES).index(s) + 1 in MY_SAMPLES)]
print('Samples assigned to this run:', MY_SAMPLES or 'all')
print(f'Already done in this folder: {sum(os.path.exists(SALDIR + x + "/quant.sf") for x in SAMPLES)} | to do now: {len(pending)}')
for f in glob.glob(TMP + '*.part'): os.remove(f)

def fetch(srr):
    dst = TMP + srr + '.sra'
    if not os.path.exists(dst):
        try: download(S3.format(srr), dst)
        except Exception as e: print(f'    background download of {srr} failed: {e}')
threads = {}
def prefetch(srr):
    th = threading.Thread(target=fetch, args=(srr,), daemon=True); th.start(); threads[srr] = th
if pending: prefetch(pending[0][1])

def nlines(path):
    r = subprocess.run(f'wc -l < "{path}"', shell=True, capture_output=True, text=True)
    return int(r.stdout.strip() or 0)

for k, (i, srr, title) in enumerate(pending):
    t0 = time.time(); print(f'\n[{i}/17] {srr} ({title})', flush=True)
    threads[srr].join()
    if k + 1 < len(pending): prefetch(pending[k + 1][1])
    sra = TMP + srr + '.sra'
    if not os.path.exists(sra) or os.path.getsize(sra) < 1e8:
        fetch(srr)                                  # one retry in the foreground
    print(f'    .sra ready: {os.path.getsize(sra)/1e9:.1f} GB  (+{(time.time()-t0)/60:.1f} min)', flush=True)

    t1 = time.time(); outd = TMP + srr + '_fq/'; os.makedirs(outd, exist_ok=True)
    sh(f'{FQD} -X {N_PAIRS} --split-files -O {outd} {sra}')
    r1, r2 = glob.glob(outd + '*_1.fastq'), glob.glob(outd + '*_2.fastq')
    assert r1 and r2, f'fastq-dump produced: {os.listdir(outd)}'
    n1, n2 = nlines(r1[0]), nlines(r2[0])
    print(f'    reads extracted in {(time.time()-t1)/60:.1f} min | R1={n1:,} R2={n2:,}', flush=True)
    assert n1 == n2 and n1 > 0, 'R1/R2 mismatch'

    t2 = time.time(); q = WORK + 'q_' + srr
    r = subprocess.run(f'{SALMON} quant -i {IDX} -l A -p {THREADS} --validateMappings '
                       f'-1 {r1[0]} -2 {r2[0]} -o {q}', shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stderr[-3000:]); raise RuntimeError(f'Salmon failed for {srr}')
    print(f'    Salmon finished in {(time.time()-t2)/60:.1f} min', flush=True)
    shutil.copytree(q, SALDIR + srr, dirs_exist_ok=True)
    shutil.rmtree(q, ignore_errors=True); shutil.rmtree(outd, ignore_errors=True); os.remove(sra)
    print(f'    done in {(time.time()-t0)/60:.1f} min', flush=True)

# ---------------- 5. Gene-level matrix (only when all 17 are here) ---
done = [s for s in SAMPLES if os.path.exists(SALDIR + s + '/quant.sf')]
if len(done) < 17:
    tag = '_'.join(str(x) for x in MY_SAMPLES) if MY_SAMPLES else 'partial'
    zipf = shutil.make_archive(BASE + f'salmon_results_samples_{tag}', 'zip', SALDIR)
    print(f'\n{len(done)}/17 samples in this folder: {[list(SAMPLES).index(s)+1 for s in done]}')
    print('Results zipped to:', zipf)
    print('Send this zip to Aditi (she unzips it into her Drive folder 05_Salmon_Batch2).')
else:
    cnt, tpm, rate = {}, {}, {}
    for srr, title in SAMPLES.items():
        q = pd.read_csv(SALDIR + srr + '/quant.sf', sep='\t', index_col=0)
        g = tx2gene.reindex(q.index).fillna(pd.Series(q.index, index=q.index))
        cnt[title] = q['NumReads'].groupby(g.values).sum()
        tpm[title] = q['TPM'].groupby(g.values).sum()
        try: rate[title] = json.load(open(SALDIR + srr + '/aux_info/meta_info.json'))['percent_mapped']
        except Exception: rate[title] = None
    cnt = pd.DataFrame(cnt).round().astype(int); cnt.index.name = 'gene_id'
    tpm = pd.DataFrame(tpm); tpm.index.name = 'gene_id'
    cnt[sorted(cnt.columns)].to_csv(BASE + '06_Count_Matrix/batch2_salmon_gene_counts.csv')
    tpm[sorted(tpm.columns)].to_csv(BASE + '06_Count_Matrix/batch2_salmon_gene_TPM.csv')
    print('\nMapping rate (%) per sample:'); print(pd.Series(rate).round(1).to_string())
    print('\nGene count matrix:', cnt.shape, '-> 06_Count_Matrix/batch2_salmon_gene_counts.csv')
    print('Genes with >=10 reads in >=3 samples:', int(((cnt >= 10).sum(axis=1) >= 3).sum()))
