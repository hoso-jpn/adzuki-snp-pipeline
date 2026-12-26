# crop-variant-pipeline

公開WGSデータから二倍体作物のコホートvariantとgenomic selection（GS）向けSNP dosage matrixを生成する、Nextflow DSL2ベースの研究開発パイプラインです。現在の検証済みの実例はアズキ（*Vigna angularis*）です。

現在の`main`は、paired-end FASTQのQC・trimmingからBWA-MEM2 mapping、duplicate marking、GATK HaplotypeCaller gVCF、GenomicsDBImport / GenotypeGVCFsによるJoint Genotyping、hard filtering、variant QC、GS panel、MultiQCまでを一つの実行可能workflowとして実装しています。synthetic fixtureでCIを自動化し、アズキの公開WGSでは5→10→20検体までend-to-end実行しています。

> **位置づけ**: 実験的な植物ゲノミクス研究リポジトリです。20検体までの実データ動作は確認していますが、327検体scale、本番SLA、variant call精度の優位性、hard-filter閾値の生物学的最適性を保証するものではありません。

> **名称変更**: このrepositoryは旧名`adzuki-snp-pipeline`から`crop-variant-pipeline`へ改名しました。旧URLはGitHubがredirectします。workflow file・process名・workflow identifier（`workflows/adzuki_snp_pipeline.nf`、`ADZUKI_SNP_PIPELINE`）は、`withName` selectorや既存run・`-resume`との互換性のため現時点では変更していません。

## 対象作物と前提

- **対象**: 二倍体作物。GS panelのgenotype encoding `diploid_additive_dosage_v1`は二倍体専用で、GS panelを有効にする場合は`--sample_ploidy`を`2`（既定値）にする必要があります。`sample_ploidy`が2以外で`enable_gs_panel`が有効な場合は起動前に拒否します。
- **検証済みの実例**: アズキ（Longxiaodou 4 reference、公開WGS最大20検体のend-to-end実行）。設定例・benchmark・evidenceはアズキのものをそのまま保持しています。
- **他の二倍体作物**: reference bundleとsamplesheetを差し替えれば同じworkflowを実行できる設計ですが、アズキ以外の作物での実データ検証は未実施です。hard-filter thresholdも作物・集団ごとの再評価が必要です。
- **対象外**: 倍数体（polyploid）作物は現時点でscope外です。

## 現在の到達点

| 項目 | 状態 | 根拠・制約 |
| --- | --- | --- |
| Nextflow DSL2 E2E | 実装済み | strict syntax、parameter / samplesheet validation、digest-pinned containers |
| QC / trimming / mapping | 実装済み | raw/trimmed FastQC、fastp、BWA-MEM2→samtools sort pipe、MarkDuplicates、SAMtools QC |
| Joint Genotyping | 実装済み | HaplotypeCaller gVCF → GenomicsDBImport → GenotypeGVCFs → GatherVcfs |
| Variant filtering / QC | 実装済み | SNP/indel hard filtering、PASS抽出、bcftools stats、FILTER/annotation coverage、record accounting |
| GS panel | 実装済み | normalization、split後再分類、独立再filter、`-1/0/+1/nan` dosage matrix、metadata、accounting、manifest |
| MultiQC | 実装済み | MultiQC 1.35。raw/trimmed FastQC ZIP、fastp JSON、MarkDuplicates、SAMtools QCを明示allowlistで集約 |
| Synthetic CI | 実装済み | Python unit tests、Nextflow lint、pipeline/module-level nf-test、GitHub Actions |
| Real cohort | 20検体まで検証済み | Issue #26で5検体、Issue #33で10→20検体。30検体は追加情報量とコストを比較し明示的にskip |
| Classifier memory | streaming化済み | Issue #35。10/20検体targeted replayでPython RSS約20.8/20.9 MiB、swap delta 0 |
| 50検体超Joint Genotyping | 51検体でtargeted benchmark済み | Issue #45。sample-name-map・20 Mb window採用、grouping・ReblockGVCF・consolidate不採用。productionは未変更 |
| 327検体 | **NO-GO** | Issue #45のresource envelopeで、GenotypeGVCFs memoryとstorageが現行契約を超えると投影。再評価条件はbenchmark文書に記載 |
| Hard-filter biological calibration | 未確立 | 現在値は設定可能な運用上の出発点。truth setなしに最適性を主張しない |
| Production use | 非対応 | research / engineering validation repository |

## Pipeline

```text
paired-end FASTQ
  ├─ FastQC (raw)
  ├─ fastp
  ├─ FastQC (trimmed)
  └─ BWA-MEM2 | samtools sort
       └─ sample-level merge
            └─ GATK MarkDuplicates
                 ├─ SAMtools flagstat / stats / idxstats
                 └─ GATK HaplotypeCaller (gVCF)
                      └─ GenomicsDBImport
                           └─ GenotypeGVCFs
                                └─ GatherVcfs
                                     ├─ SNP / indel selection
                                     │    └─ VariantFiltration
                                     │         ├─ PASS VCF
                                     │         └─ variant / FILTER / annotation QC
                                     └─ GS lineage
                                          └─ bcftools norm -m-
                                               └─ split-record classification
                                                    └─ GS-specific re-filter
                                                         └─ dosage matrix + metadata + accounting + manifest

QC artifacts ───────────────────────────────────────────────→ MultiQC
```

## Quick start

必要要件はJava 17以降、Nextflow 26.04.6、Dockerです。現在pinしているproduction containersはLinux AMD64を主対象としています。

```bash
NXF_VER=26.04.6 nextflow lint .

NXF_VER=26.04.6 \
  nextflow run . \
  -profile test,docker
```

Apple Siliconでsynthetic functional testを行う場合はDocker emulation profileを使用します。これはperformance benchmark用ではありません。

```bash
NXF_VER=26.04.6 \
  nextflow run . \
  -profile test,docker_amd64
```

container taskは`docker`/`docker_amd64`のどちらでも起動したhost user（`-u $(id -u):$(id -g)`）として実行され、work directoryとpublished artifactは実行ユーザー所有で生成されます。実行契約と既知の制約は[`docs/docker_host_user_execution.md`](docs/docker_host_user_execution.md)です。

## 入力契約

### Samplesheet

CSVで、以下の列を使用します。

| 列 | 必須 | 意味 |
| --- | --- | --- |
| `sample_id` | Yes | biological sample ID。同一sampleの複数read groupを許容 |
| `read_group_id` | Yes | samplesheet全体で一意 |
| `fastq_1` | Yes | paired-end R1 |
| `fastq_2` | Yes | paired-end R2 |
| `library_id` | Yes | library ID |
| `platform` | Yes | 現行contractは`ILLUMINA` |
| `platform_unit` | No | flowcell / lane / barcode等 |

必須値欠損、存在しないFASTQ、R1/R2同一path、重複`read_group_id`、FASTQのread-group間再利用、想定外列は解析process開始前に拒否します。

### Reference bundle

`reference_id`、`reference_name`、`reference_fasta`を必須とし、`reference_accession`、`reference_species`、`reference_cultivar`、prebuilt FAI / sequence dictionary / BWA-MEM2 indexを任意指定できます。index未指定時はworkflow内で生成します。

Longxiaodou 4の設定例は[`conf/references/longxiaodou4.config.example`](conf/references/longxiaodou4.config.example)です。実データ検証ではGCF_016808095.1 / ASM1680809v1を使用しました。参照assemblyの異なる結果を直接互換とみなしてはいけません。

Issue #68以降、FASTA実配列とFAIのoffset/line幅、dictionary M5、BWA index生成元をmapping前に検証します。prebuilt BWA indexには同一bundleの`--reference_bundle_manifest`が必須です。生成元不明の場合はFASTAからindexを再生成してください。詳細は[`docs/reference_bundle_validation.md`](docs/reference_bundle_validation.md)を参照してください。

## 主要パラメータ

| Parameter | Default | Contract |
| --- | ---: | --- |
| `sample_ploidy` | `2` | run全体のglobal ploidy。HaplotypeCaller / GenotypeGVCFsへ明示伝播 |
| `enable_gs_panel` | `true` | GS lineageのON/OFF。GS panelのgenotype encoding (diploid_additive_dosage_v1) はdiploid-only |
| `optical_duplicate_pixel_distance` | `100` | GATK MarkDuplicatesへ伝播。flowcell特性に応じて設定 |
| `genomicsdb_batch_size` | `50` | GenomicsDBImportへ伝播。50+ sampleでの実batching性能は未検証 |
| `gs_genotype_quality_mask` | `false` | GS panelでgenotype単位のDP/GQ maskを有効化 (Issue #64)。site hard filterとは別工程 |
| `gs_genotype_min_dp` / `gs_genotype_min_gq` | なし | mask有効時のみ指定可能。境界値はpass。未校正のため既定値を置かない |
| `gs_genotype_missing_format_field` / `gs_genotype_missing_value` / `gs_genotype_malformed_value` | `reject` | FORMAT欠落・値欠落・不正値の扱い (`reject` / `unevaluated` / `mask`)。0やpassへ暗黙変換しない。mask無効時に`reject`以外を指定すると起動前に拒否 |

SNP / indel hard-filter thresholdもparameter化されています。現在値はGATK系の一般的なhard-filter値を出発点としたもので、Longxiaodou 4 / PRJNA1138464 / アズキ集団に対する最適値ではありません。

20-sample public cohortでannotation分布・欠損率・事前定義3条件の感度を実測し、現行thresholdとGATK FILTERのrecord単位一致を確認しました。判断は**KEEP**です。truth setによる生物学的妥当性・accuracyは未検証であり、default thresholdは変更していません。

## 主要出力

```text
<outdir>/
├── qc/
│   ├── fastqc/
│   ├── fastp/
│   ├── alignment/
│   ├── variants/
│   └── multiqc/
│       ├── multiqc_report.html
│       ├── multiqc_config.yaml
│       ├── multiqc_version.txt
│       └── multiqc_data/
├── alignment/
├── variants/
│   ├── gvcf/
│   ├── raw/
│   ├── by_type/
│   ├── filtered/
│   ├── pass/
│   ├── gs_normalized/
│   ├── gs_classified/
│   ├── gs_filtered/
│   └── gs_pass/
├── gs_panel/
│   ├── cohort.gs_panel.genotype_matrix.tsv.gz
│   ├── cohort.gs_panel.sample_metadata.tsv
│   ├── cohort.gs_panel.variant_metadata.tsv
│   ├── cohort.gs_panel.genotype_encoding_accounting.tsv
│   ├── cohort.gs_panel.record_accounting.tsv
│   ├── cohort.gs_panel.manifest.json
│   └── (gs_genotype_quality_maskのみ) quality_masked.vcf.gz(.tbi) / genotype_quality_policy.json / genotype_quality_mask_verification.*
└── provenance/
    └── cohort.run_manifest.json
```

詳細なGS contractは[`docs/gs_panel_data_contract.md`](docs/gs_panel_data_contract.md)、run-level provenance contractは[`docs/run_manifest_data_contract.md`](docs/run_manifest_data_contract.md)、MultiQC contractは[`docs/multiqc.md`](docs/multiqc.md)を参照してください。

全processの公開先・copy mode・file patternは`nextflow.config`の`process` blockを唯一の正本とします。`modules/local/*.nf`は計算とoutput channelの契約だけを持ち、公開layoutを直接決めません。

### Run provenance manifest

Issue #42 / PR #56で、run-level provenance manifestをNextflow DAGの正式な最終工程にしました。成功したrunは必ず`provenance/cohort.run_manifest.json` (schema v2) を生成します。手動のpost-run CLI実行は不要です。

記録内容は、入力FASTQのbasename + SHA256 (samplesheet順)、reference bundle (FASTA / FAI / dict / BWA-MEM2 index 5本) のbasename + SHA256、pipelineのfull 40桁git SHA、実行時のNextflow version、material parameters、cohort / sample / variant type accounting、GS panel manifestのsummary (GS無効時は`null`)、主要成果物のchecksumです。

`containers`は**そのrunで実際に実行されたprocess単位**で、各processのeffective `task.container` (override解決後の実測値) を記録します。tool種別へまとめず、`fastqc_raw`と`fastqc_trimmed`、`gatk_variantfiltration`と`gatk_variantfiltration_gs`のようなaliasも分離します。実行されなかったprocess (prebuilt reference使用時の`bwa_mem2_index`、GS無効時のGS 8 process) はkeyごと出しません。

manifest生成はbest-effortではありません。BUILD_RUN_MANIFESTは通常の必須processで、失敗すればpipelineも失敗します。「解析は成功したが証跡が無い」状態を正常終了にしないためです。またmanifestは実行された全processのcontainer provenanceに依存するため、MultiQCを含むQC branchが完了する前には生成できません。

manifestにはhost絶対path、username、workDir/launchDir、private IP、credential、生sequenceを記録しません。

過去のIssue #26/#33のreal-cohort manifest (schema v1) は書き換えていません。standalone CLI (`--mode legacy-v1`、既定) もそのまま使えます。

### GS dosage contract

variant rows × sample columnsのTSVで、diploid biallelic genotypeを以下へ変換します。

| GT | dosage |
| --- | ---: |
| `0/0` | `-1` |
| `0/1`, `1/0` | `0` |
| `1/1` | `+1` |
| missing / unsupported | `nan` |

phased genotypeはallele countが同じなら同じdosageです。`gs_genotype_quality_mask`を有効にした場合だけ、DP/GQ policyを満たさないcallも`nan`になり、同じ判定を反映した派生VCF・理由別会計・policy hashが出力され、GS manifestはschema v3になります。無効時 (default) はGS manifest (schema v2) を含め、出力はIssue #64以前と同じです。variant keyは`CHROM:POS:REF:ALT`相当の正規化済みidentityを使用し、sample順はVCF header順を維持します。

## MultiQC

Issue #38 / PR #40でMultiQC 1.35を統合しました。containerはtagとdigestで固定し、version check、AI機能、MegaQC uploadを無効化しています。

明示的に取り込む7 input categoriesは以下です。

- raw FastQC ZIP
- trimmed FastQC ZIP
- fastp JSON
- GATK MarkDuplicates metrics
- SAMtools flagstat
- SAMtools stats
- SAMtools idxstats

FastQC / fastp HTML、BWA logs、FASTQ/BAM/VCF、variant QC、GS artifactsはMultiQC inputへ渡しません。synthetic main fixtureでは23 source filesを6 standard module/section source classesとして取り込みます。single-sample / single-read-group境界もreal workflow lineageを通るnf-testで検証しています。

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

## Releases

Versioned research releasesは[GitHub Releases](https://github.com/hoso-jpn/crop-variant-pipeline/releases)で公開します。`v0.2.0`のrelease scopeとvalidation notesのreview可能な正本は[`docs/releases/v0.2.0.md`](docs/releases/v0.2.0.md)です。

- [`v0.2.0`](https://github.com/hoso-jpn/crop-variant-pipeline/releases/tag/v0.2.0) — 最初の明示的なversioned research release。release対象commitは`dc87eb8fdba0294482fc5fdba991c2a34f1569e2`です。

次のversionへ持ち越すrelease notes素材は[`docs/releases/unreleased.md`](docs/releases/unreleased.md)に記録します。

`v0.2.0`が固定するcontractは、synthetic profileとCIで検証されるNextflow DSL2 workflow、FastQCからGS panel生成までのmodule contract、pin済みcontainer digest、および公開WGS 20検体までのreal E2E evidenceです。reference FAI/dictionaryのname、length、order整合性は、sample依存のmappingと全variant calling processに対するhard dataflow gateです。

以下は`v0.2.0`時点で未検証です。

- MultiQC統合はsynthetic fixtureのみで検証しています。real 20検体でのMultiQC再実行は未実施です。
- hard-filter thresholdの生物学的妥当性は未確立です。truth setがないため`FILTER=PASS`は「設定された規則を通過した」以上の意味を持たず、accuracy / precision / recallは主張しません。
- 30検体stageはコストと情報量の比較により明示的にskipしており、失敗ではなく未測定です。
- 51検体でGenomicsDBの50 + 1 batchingを実測しましたが、production pipelineへの反映と327検体full cohortは未実施です。`genomicsdb_batch_size=50`は初期運用値であり最適化値ではありません。
- BQSRは検証済みknown-sites未確立のため意図的に除外しています。
- production SLAとvariant call精度の優位性は保証しません。

## Real-cohort evidence

### 5 samples — Issue #26

公開WGS 5検体をSeedcore-01でFASTQからGS panelまでE2E実行しました。wall time、resource、storage、variant accounting、input/reference/container checksumを記録しています。

- [`docs/real_cohort_e2e.md`](docs/real_cohort_e2e.md)
- [`docs/real_cohort_e2e_run_manifest.json`](docs/real_cohort_e2e_run_manifest.json)

### 10 → 20 samples — Issue #33

公開WGSを10検体、20検体へ段階拡張しました。20検体でHaplotypeCaller実concurrency 8/8を確認し、GS panelは9,252,873 variants × 20 samplesまで生成しました。

30検体は「失敗したから未実施」ではなく、10/20検体でdownstream memory budget再調整が繰り返し必要になったこと自体をscale findingとし、追加情報量と計算コストを比較して明示的にskipしました。20–30 sample operational decisionは**Conditional Go**です。

- [`docs/real_cohort_scale_validation.md`](docs/real_cohort_scale_validation.md)
- `docs/real_cohort_scale_validation_10sample_manifest.json`
- `docs/real_cohort_scale_validation_20sample_manifest.json`

### 50+ sample Joint Genotyping — Issue #45

327検体full E2Eの前段として、51検体以上の同一lineage gVCFだけを使い、sample-name-map、
interval split/group、ReblockGVCFs、consolidateを一要因ずつ比較するtargeted benchmark手順を
実行しました。51検体でE0〜E4、13/26/51検体のscaling補助測定、327検体resource envelopeを記録し、
full 327-sample runのGateは**NO-GO**です（GenotypeGVCFs memoryとstorageが現行契約を超える投影）。
production設定は変更していません。

- [`docs/joint_genotyping_50plus_benchmark.md`](docs/joint_genotyping_50plus_benchmark.md)

### Streaming classifier — Issue #35

`CLASSIFY_NORMALIZED_VARIANTS`の全件materializationをlocus-local streamingへ変更しました。formal 10/20-sample targeted replayではclassifier Python peak RSSが約20.8 / 20.9 MiB、host swap delta 0となり、旧実装の28.47 / 53.36 GiBから構造的に改善しました。

- [`docs/classify_normalized_variants_streaming_benchmark.md`](docs/classify_normalized_variants_streaming_benchmark.md)

## 科学的な境界

### BQSR

実施しません。Longxiaodou 4 referenceに対して検証済みのknown-sites resourceを確立していないためです。bootstrap BQSRも現在のscope外です。

### Hard filtering

`FILTER=PASS`は「設定されたhard-filter規則を通過した」ことだけを意味します。truth setがないため、variant callの正しさや最適なthresholdを意味しません。annotation欠損はthreshold通過と区別してQCします。

Issue #46のreal-cohort calibrationは、事前定義した探索scenarioと再現可能な集計手順を[`docs/hard_filter_threshold_calibration.md`](docs/hard_filter_threshold_calibration.md)に固定しています。20検体artifactの実測結果とdecision recordは#46 / PR #60で記録済みです。判断はKEEPで、default thresholdは変更していません。

### 変異品質の根拠と納品可能範囲 (Issue #65)

*Vigna angularis*にはindependent truth setが見つからず、実データについてprecision/recall等の精度は主張しません。
次の3つを、GCF_016808095.1上の領域別に機械可読で記録しています。

- evidence class別の評価契約
- 公開資産audit
- 領域資産（N/gap、WindowMasker repeat、homopolymer、GC、mappability）

既存artifactを使ったcallable/depth、caller一致、downsampling安定性、同一BioSampleのcross-platform自己一致、GS panelのsite filter／genotype mask比較も同様です。
これらを、evidence class別の上限を超えない**delivery-support matrix**にまとめています。
thresholdやproduction defaultは変更していません。

- [`docs/issue65_callable_region_quality_benchmark.md`](docs/issue65_callable_region_quality_benchmark.md)

### GS panel

MAF / call-rate filtering、LD pruning、imputation、GS model trainingはこのrepositoryのscope外です。現在のGS panelはvariant-calling outputから下流解析へ渡すための監査可能なdata packageです。

## 次の開発課題

#44（GS matrix streaming）、#43（FILTER QC streaming）、#45（51検体Joint Genotyping benchmark）、#46（annotation感度）は完了済みです。過去の実測は各documentに保持しています。

事業化follow-upは#68（FASTA/prebuilt bundle検証）と#69（実行DAGへの採用戦略・資源plan・再開検証）です。#69のrun planは20検体E2Eと51検体targeted benchmarkを区別し、327検体NO-GOを維持します。新profileの実データ51検体replay・受託SLAは未確立です。詳しくは[`docs/joint_execution_profile.md`](docs/joint_execution_profile.md)を参照してください。

## データ取扱い

この公開repositoryには公開データ由来のsanitized evidence、synthetic/re-distributable fixtures、code/config/docsのみを置きます。顧客データ、前職由来の非公開データ、生FASTQ/BAM/gVCF/VCF、credential、private infrastructure情報はcommitしません。

実際の受託案件におけるtransfer / retention / deletion / external AI service non-disclosureの前提は[`docs/customer_data_handling.md`](docs/customer_data_handling.md)に記載しています。

## 関連リポジトリ

- [`crop-gwas-evidence`](https://github.com/hoso-jpn/crop-gwas-evidence)（旧`adzuki-gwas-analysis`） — 公開GWAS summary statisticsの解析
- [`crop-genomic-selection`](https://github.com/hoso-jpn/crop-genomic-selection)（旧`genomic-prediction-resnet-hybrid`） — GBLUP / neural genomic prediction benchmark

これらは現時点で自動化されたSNP→GWAS→GS end-to-end systemとして接続されていません。

## Author

**Yusuke Hosokawa** — independent researcher / AI engineer  
Plant Genetics × Edge AI × Physical AI

- [GitHub](https://github.com/hoso-jpn)
- [researchmap](https://researchmap.jp/hosokawa-yusuke)
- [Florigen AI](https://florigen.ai)
- [Breeding Science (2025)](https://doi.org/10.1270/jsbbs.24058)

## License

MIT License. See [LICENSE](LICENSE).
