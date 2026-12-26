# crop-variant-pipeline

公開WGSデータから二倍体作物のコホートvariantとgenomic selection（GS）向けSNP dosage matrixを生成する、Nextflow DSL2ベースの研究開発パイプラインです。paired-end FASTQのQC・mappingからJoint Genotyping、hard filtering、GS panel、MultiQCまでを一つのworkflowで実行します。検証済みの実例はアズキ（*Vigna angularis*、公開WGS 20検体までE2E）です。

> **位置づけ**: 実験的な研究リポジトリです。327検体scale、本番SLA、variant call精度の優位性、hard-filter閾値の生物学的最適性は保証しません。
>
> **名称変更**: 旧名`adzuki-snp-pipeline`から改名しました（旧URLはredirectされます）。`withName` selectorや既存run・`-resume`との互換性のため、`workflows/adzuki_snp_pipeline.nf`・`ADZUKI_SNP_PIPELINE`などの名前は旧名のままです。

## できること / できないこと

**できること**

- paired-end WGS FASTQ → FastQC / fastp → BWA-MEM2 → MarkDuplicates → HaplotypeCaller gVCF → GenomicsDBImport / GenotypeGVCFs → SNP/indel hard filtering → PASS VCFとvariant QC
- GS向けの`-1/0/+1/nan` dosage matrixと、sample / variant metadata・accounting・manifestの生成
- MultiQCレポートと、入力FASTQ・reference・実行containerのSHA256等を記録するrun provenance manifestを毎run出力
- digest-pinned containersとsynthetic fixtureによるCI

**できないこと（scope外・未確立）**

- 倍数体作物。GS panelは二倍体専用で、`--sample_ploidy`は`2`（既定値）である必要があります
- BQSR（検証済みknown-sitesが未確立のため実施しません）
- MAF / call-rate filtering、LD pruning、imputation、GS model training（下流解析の範囲です）
- variant callのprecision / recallや閾値最適性の主張（truth setがありません）
- 327検体full cohort（**NO-GO**）とproduction use
- アズキ以外の作物での実データ検証（未実施。reference bundleとsamplesheetを差し替えれば実行できる設計です）

## Quick start

必要要件: Java 17以降、Nextflow 26.04.6、Docker（pin済みcontainersはLinux AMD64が主対象）。

synthetic fixtureでのtest run:

```bash
NXF_VER=26.04.6 nextflow run . -profile test,docker
```

Apple Siliconでは`-profile test,docker_amd64`を使います（functional test用で、performance benchmark用ではありません）。Dockerを使えないHPCやネットワークのない計算機向けに`-profile apptainer` / `-profile singularity`があり、digest固定imageからSIF cacheを作る手順は[`docs/apptainer.md`](docs/apptainer.md)です（実際のApptainerでの通し実行は未確認）。

自分のデータで実行する場合は、samplesheet（`--input`）とreference bundleを指定します。reference設定は[`conf/references/longxiaodou4.config.example`](conf/references/longxiaodou4.config.example)を参考にしてください。

```bash
NXF_VER=26.04.6 nextflow run . -profile docker \
  --input samplesheet.csv --outdir results \
  -c my_reference.config
```

21〜51検体は`--joint_review_file`による承認が必要で、51検体を超えるrunは拒否されます。Longxiaodou 4とsynthetic以外のreferenceは少数検体でもreviewが必要です。詳細は[`docs/joint_execution_profile.md`](docs/joint_execution_profile.md)です。

## 入力と出力

| 種別 | 内容 |
| --- | --- |
| 入力: samplesheet (CSV) | `sample_id`, `read_group_id`, `fastq_1`, `fastq_2`, `library_id`, `platform`（`ILLUMINA`）, `platform_unit`（任意） |
| 入力: reference bundle | 必須は`reference_id`, `reference_name`, `reference_fasta`。FAI / dict / BWA-MEM2 indexは任意（未指定時は生成） |
| 出力: `variants/pass/` | hard filter後のPASS VCF |
| 出力: `gs_panel/` | `cohort.gs_panel.genotype_matrix.tsv.gz`（variant × sample dosage）、metadata、accounting、manifest |
| 出力: `qc/multiqc/` | `multiqc_report.html`などのMultiQC集約 |
| 出力: `provenance/` | `cohort.run_manifest.json`（run-level provenance） |

入力の検証規則、主要パラメータ、出力の全layoutとdosage contractは[`docs/usage.md`](docs/usage.md)にあります。

## ドキュメント

- [実行方法・入力・パラメータ・出力](docs/usage.md) — pipeline図、samplesheet / reference bundle契約、主要パラメータ、出力layout、provenance manifest、GS dosage contract
- [検証状況・実データ証跡・科学的な境界](docs/validation_status.md) — 到達点一覧、5→10→20検体の実データ証跡、51検体benchmark、BQSR / hard filteringの境界、次の開発課題
- [開発・テスト・CI](docs/development.md) — Python / Nextflow lint、unit tests、`nf-test test`、GitHub Actions、データ取扱いポリシー
- 個別の契約: [GS panel](docs/gs_panel_data_contract.md) / [run manifest](docs/run_manifest_data_contract.md) / [reference bundle検証](docs/reference_bundle_validation.md) / [MultiQC](docs/multiqc.md) / [Docker host user実行](docs/docker_host_user_execution.md) / [Joint Genotyping実行計画](docs/joint_execution_profile.md)

## Releases

Versioned research releasesは[GitHub Releases](https://github.com/hoso-jpn/crop-variant-pipeline/releases)で公開します。

- [`v0.2.0`](https://github.com/hoso-jpn/crop-variant-pipeline/releases/tag/v0.2.0) — 最初の明示的なversioned research release。release対象commitは`dc87eb8fdba0294482fc5fdba991c2a34f1569e2`です。scopeとvalidation notesの正本は[`docs/releases/v0.2.0.md`](docs/releases/v0.2.0.md)です。

次のversionへ持ち越すrelease notes素材は[`docs/releases/unreleased.md`](docs/releases/unreleased.md)に記録します。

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

## Citation / License

引用情報は[`CITATION.cff`](CITATION.cff)にあります。MIT License. See [LICENSE](LICENSE).
