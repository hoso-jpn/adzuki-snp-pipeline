# CLAUDE.md

crop-variant-pipeline: 二倍体作物の公開WGS FASTQからコホートVCFとGS向けSNP dosage matrixを作るNextflow DSL2パイプライン。
背景・使い方・入出力・検証状況は [README.md](README.md) と [docs/](docs/)（特に [docs/usage.md](docs/usage.md)、
[docs/development.md](docs/development.md)）が正。ここにはCIと同じ確認コマンドと、コードから自明でない規則のみ置く。

## 変更後に実行する（CIと同一）

Python 3.12、開発依存は `requirements-dev.txt` の固定版（`python3 -m pip install --requirement requirements-dev.txt`）。

```bash
# Lint workflow
ruff check bin tests/bin tests/scripts benchmarks/issue45 benchmarks/issue64 benchmarks/issue65
ruff format --check bin tests/bin tests/scripts benchmarks/issue45 benchmarks/issue64 benchmarks/issue65

# Test workflow（Nextflow 26.04.6 / Java 21、nf-test 0.9.5、nf-testはDockerが必要）
python3 -m unittest discover -s tests/bin -v
nextflow lint .
nf-test test <.github/workflows/test.yml に列挙された .nf.test ファイル> --ci
```

- ruff の対象パスは `.github/workflows/lint.yml` と同じ6つ。docs/development.md の例より広いので、CIの方に合わせる。
- nf-test は CI では列挙したファイルのみを `--ci` で実行する。ファイルを追加したら workflow の列挙も更新する。
- CIはほかに `tests/scripts/check_issue45_generation.py`・`check_issue45_benchmark.py`（nf-test job）と
  `tests/scripts/check_issue69_resume.py`（resume-regression job）、`tests/scripts/check_apptainer_profile.py`（nf-test job、`nextflow config`で
  apptainer/singularity profileの解決結果を確認）を実行する。引数は test.yml を参照。
- パイプライン実行時は run provenance manifest のため、git checkout 上の clean な working tree
  （未commitの変更・untrackedファイルなし）が必要。`main.nf` のチェックで解析前に停止する。

## 旧名の識別子は変更しない

リポジトリ名は旧 `adzuki-snp-pipeline` から改名済みだが、次のような旧名の識別子は意図的に残している。
`withName` selector（nextflow.config ほか）、既存runとの互換性、`-resume` のcacheがこれらの名前に依存するため、
名前の変更・一括置換をしない。

- `workflows/adzuki_snp_pipeline.nf` とworkflow名 `ADZUKI_SNP_PIPELINE`
- process名（`BWA_MEM2_MEM_SORT`、`GATK_HAPLOTYPECALLER` など、`withName` で参照されるもの）
- `tests/pipeline/adzuki_snp_pipeline.nf.test` などのテストファイル名

## データ

- 生FASTQ/BAM/gVCF/VCF、credential、private infrastructure情報はcommitしない。
  置いてよいのは公開データ由来のsanitized evidence、synthetic/再配布可能なfixture、code/config/docsのみ（docs/development.md）。

## Git / GitHub 操作

- push と merge（force push などの履歴を書き換える操作を含む）は、リポジトリ所有者の明示的な承認がある場合のみ行う。
