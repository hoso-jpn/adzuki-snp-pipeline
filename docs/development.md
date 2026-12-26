# 開発・テスト・CI

## Tests and CI

Pythonの開発・CI依存はPython 3.12環境へ固定版を導入します。

```bash
python3 -m venv .venv
.venv/bin/python -m pip install --requirement requirements-dev.txt
```

`.gitignore`は未追跡（untracked）の`.env`系ファイル、仮想環境、tool cacheの誤追加を防ぎます。
既に追跡済み（tracked）のファイルには適用されず、secret scanの代わりにはなりません。
`.env.example` / `.env.*.example`とsynthetic sequencing fixturesは追跡可能です。
ローカルの環境・秘密情報ファイルを削除する必要はありません。

Pythonだけで実行できるのは次の3つです。

```bash
.venv/bin/ruff check bin tests/bin tests/scripts
.venv/bin/ruff format --check bin tests/bin tests/scripts

python3 -m unittest discover -s tests/bin -v
```

Nextflow lintとnf-testはNextflow 26.04.6を、nf-testはさらにDockerを必要とします。nf-testは
CIと同じ0.9.5をPATHへ導入します（`curl -fsSL https://get.nf-test.com | bash -s -- --version 0.9.5`
等でinstallし、`nf-test`として実行できる状態にします）。

```bash
NXF_VER=26.04.6 nextflow lint .

NXF_VER=26.04.6 \
  nf-test test \
  tests/pipeline/adzuki_snp_pipeline.nf.test \
  tests/modules/*.nf.test \
  --profile "test,docker"
```

現在のtest suiteは、synthetic 2 sample / 3 read-group E2E、diploid/haploid genotype contract、mapping + sort、duplicate marking、reference FAI/dict整合、single-input GenomicsDBImport/GatherVcfs、MIXED variant contract、GS normalization、MultiQC input/output semantics、run-level provenance manifestなどを自動検証します。

Issue単位でfocused runもできます。

```bash
nf-test test --tag issue42_run_manifest   # run-level provenance manifest
nf-test test --tag issue52_containers     # container identity provenance
nf-test test --tag issue51_host_user      # container出力のhost user所有
```

GitHub Actionsはmainへのpushと、base branchを問わず全pull requestで、Python 3.12と`requirements-dev.txt`の固定版を使ったRuff lint / format check、Nextflow lint、Python unit tests、nf-testを実行します。stacked PR（baseがmain以外のPR）もこの対象です。real WGS cohortはCIでは実行しません。

## データ取扱いポリシー

この公開repositoryには公開データ由来のsanitized evidence、synthetic/re-distributable fixtures、code/config/docsのみを置きます。外部から提供された非公開データ、前職由来の非公開データ、生FASTQ/BAM/gVCF/VCF、credential、private infrastructure情報はcommitしません。

外部から提供された非公開データを解析する場合のtransfer / retention / deletion / external AI service non-disclosureの前提は[`external_data_handling.md`](external_data_handling.md)に記載しています。
