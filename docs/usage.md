# 実行方法・入力・パラメータ・出力

[README](../README.md)のQuick startより詳しい実行方法と、入力・主要パラメータ・出力の契約をまとめます。

## Pipeline

現在の`main`は、paired-end FASTQのQC・trimmingからBWA-MEM2 mapping、duplicate marking、GATK HaplotypeCaller gVCF、GenomicsDBImport / GenotypeGVCFsによるJoint Genotyping、hard filtering、variant QC、GS panel、MultiQCまでを一つの実行可能workflowとして実装しています。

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

## 実行環境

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

Dockerを使えない計算機では`-profile test,apptainer`（SingularityCEは`test,singularity`）を使います。ネットワークのない計算機では、事前に`bin/apptainer_images.py build`でSIF cacheを作り、`NXF_OFFLINE=true NXF_APPTAINER_CACHEDIR=<cache>`を指定します。手順・imageとSIFの対応・検証状況は[`apptainer.md`](apptainer.md)です。

container taskは`docker`/`docker_amd64`のどちらでも起動したhost user（`-u $(id -u):$(id -g)`）として実行され、work directoryとpublished artifactは実行ユーザー所有で生成されます。実行契約と既知の制約は[`docker_host_user_execution.md`](docker_host_user_execution.md)です。

検体数・reference・memory budgetに応じたJoint Genotypingの実行計画、承認（`--joint_review_file`）、`-resume`時の検査は[`joint_execution_profile.md`](joint_execution_profile.md)を参照してください。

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

Longxiaodou 4の設定例は[`conf/references/longxiaodou4.config.example`](../conf/references/longxiaodou4.config.example)です。実データ検証ではGCF_016808095.1 / ASM1680809v1を使用しました。参照assemblyの異なる結果を直接互換とみなしてはいけません。

Issue #68以降、FASTA実配列とFAIのoffset/line幅、dictionary M5、BWA index生成元をmapping前に検証します。prebuilt BWA indexには同一bundleの`--reference_bundle_manifest`が必須です。生成元不明の場合はFASTAからindexを再生成してください。詳細は[`reference_bundle_validation.md`](reference_bundle_validation.md)を参照してください。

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

GS panelのgenotype encoding `diploid_additive_dosage_v1`は二倍体専用で、GS panelを有効にする場合は`--sample_ploidy`を`2`（既定値）にする必要があります。`sample_ploidy`が2以外で`enable_gs_panel`が有効な場合は起動前に拒否します。

### Hard-filter threshold

SNP / indel hard-filter thresholdもparameter化されています。現在値はGATK系の一般的なhard-filter値を出発点としたもので、Longxiaodou 4 / PRJNA1138464 / アズキ集団に対する最適値ではありません。

20-sample public cohortでannotation分布・欠損率・事前定義3条件の感度を実測し、現行thresholdとGATK FILTERのrecord単位一致を確認しました。判断は**KEEP**です。truth setによる生物学的妥当性・accuracyは未検証であり、default thresholdは変更していません。詳細は[`hard_filter_threshold_calibration.md`](hard_filter_threshold_calibration.md)です。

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

詳細なGS contractは[`gs_panel_data_contract.md`](gs_panel_data_contract.md)、run-level provenance contractは[`run_manifest_data_contract.md`](run_manifest_data_contract.md)、MultiQC contractは[`multiqc.md`](multiqc.md)を参照してください。

全processの公開先・copy mode・file patternは`nextflow.config`の`process` blockを唯一の正本とします。`modules/local/*.nf`は計算とoutput channelの契約だけを持ち、公開layoutを直接決めません（[`publish_output_contract.md`](publish_output_contract.md)）。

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

genotype単位のDP/GQ maskの詳細は[`gs_panel_genotype_quality_mask.md`](gs_panel_genotype_quality_mask.md)です。

### MultiQC

Issue #38 / PR #40でMultiQC 1.35を統合しました。取り込むinputは明示allowlist（raw/trimmed FastQC ZIP、fastp JSON、GATK MarkDuplicates metrics、SAMtools flagstat / stats / idxstats）だけです。container固定、offline設定、sample naming、test contractは[`multiqc.md`](multiqc.md)を参照してください。
