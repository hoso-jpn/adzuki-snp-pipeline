# 検証状況・実データ証跡・科学的な境界

[README](../README.md)の「できること / できないこと」の根拠となる、検証状況と制約の詳細です。

> **位置づけ**: 実験的な植物ゲノミクス研究リポジトリです。20検体までの実データ動作は確認していますが、327検体scale、本番SLA、variant call精度の優位性、hard-filter閾値の生物学的最適性を保証するものではありません。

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

## Real-cohort evidence

synthetic fixtureでCIを自動化し、アズキの公開WGSでは5→10→20検体までend-to-end実行しています。

### 5 samples — Issue #26

公開WGS 5検体をvalidation-hostでFASTQからGS panelまでE2E実行しました。wall time、resource、storage、variant accounting、input/reference/container checksumを記録しています。

- [`real_cohort_e2e.md`](real_cohort_e2e.md)
- [`real_cohort_e2e_run_manifest.json`](real_cohort_e2e_run_manifest.json)

### 10 → 20 samples — Issue #33

公開WGSを10検体、20検体へ段階拡張しました。20検体でHaplotypeCaller実concurrency 8/8を確認し、GS panelは9,252,873 variants × 20 samplesまで生成しました。

30検体は「失敗したから未実施」ではなく、10/20検体でdownstream memory budget再調整が繰り返し必要になったこと自体をscale findingとし、追加情報量と計算コストを比較して明示的にskipしました。20–30 sample operational decisionは**Conditional Go**です。

- [`real_cohort_scale_validation.md`](real_cohort_scale_validation.md)
- [`real_cohort_scale_validation_10sample_manifest.json`](real_cohort_scale_validation_10sample_manifest.json)
- [`real_cohort_scale_validation_20sample_manifest.json`](real_cohort_scale_validation_20sample_manifest.json)

### 50+ sample Joint Genotyping — Issue #45

327検体full E2Eの前段として、51検体以上の同一lineage gVCFだけを使い、sample-name-map、
interval split/group、ReblockGVCFs、consolidateを一要因ずつ比較するtargeted benchmark手順を
実行しました。51検体でE0〜E4、13/26/51検体のscaling補助測定、327検体resource envelopeを記録し、
full 327-sample runのGateは**NO-GO**です（GenotypeGVCFs memoryとstorageが現行契約を超える投影）。
production設定は変更していません。

- [`joint_genotyping_50plus_benchmark.md`](joint_genotyping_50plus_benchmark.md)

### Streaming classifier — Issue #35

`CLASSIFY_NORMALIZED_VARIANTS`の全件materializationをlocus-local streamingへ変更しました。formal 10/20-sample targeted replayではclassifier Python peak RSSが約20.8 / 20.9 MiB、host swap delta 0となり、旧実装の28.47 / 53.36 GiBから構造的に改善しました。

- [`classify_normalized_variants_streaming_benchmark.md`](classify_normalized_variants_streaming_benchmark.md)

## 科学的な境界

### BQSR

実施しません。Longxiaodou 4 referenceに対して検証済みのknown-sites resourceを確立していないためです。bootstrap BQSRも現在のscope外です。

### Hard filtering

`FILTER=PASS`は「設定されたhard-filter規則を通過した」ことだけを意味します。truth setがないため、variant callの正しさや最適なthresholdを意味しません。annotation欠損はthreshold通過と区別してQCします。

Issue #46のreal-cohort calibrationは、事前定義した探索scenarioと再現可能な集計手順を[`hard_filter_threshold_calibration.md`](hard_filter_threshold_calibration.md)に固定しています。20検体artifactの実測結果とdecision recordは#46 / PR #60で記録済みです。判断はKEEPで、default thresholdは変更していません。

### 変異品質の根拠と結果を提供できる範囲 (Issue #65)

*Vigna angularis*にはindependent truth setが見つからず、実データについてprecision/recall等の精度は主張しません。
次の3つを、GCF_016808095.1上の領域別に機械可読で記録しています。

- evidence class別の評価契約
- 公開資産audit
- 領域資産（N/gap、WindowMasker repeat、homopolymer、GC、mappability）

既存artifactを使ったcallable/depth、caller一致、downsampling安定性、同一BioSampleのcross-platform自己一致、GS panelのsite filter／genotype mask比較も同様です。
これらを、evidence class別の上限を超えない**delivery-support matrix**にまとめています。
thresholdやproduction defaultは変更していません。

- [`issue65_callable_region_quality_benchmark.md`](issue65_callable_region_quality_benchmark.md)

### GS panel

MAF / call-rate filtering、LD pruning、imputation、GS model trainingはこのrepositoryのscope外です。現在のGS panelはvariant-calling outputから下流解析へ渡すための監査可能なdata packageです。

## v0.2.0 releaseの検証範囲

release scopeとvalidation notesのreview可能な正本は[`releases/v0.2.0.md`](releases/v0.2.0.md)です。

`v0.2.0`が固定するcontractは、synthetic profileとCIで検証されるNextflow DSL2 workflow、FastQCからGS panel生成までのmodule contract、pin済みcontainer digest、および公開WGS 20検体までのreal E2E evidenceです。reference FAI/dictionaryのname、length、order整合性は、sample依存のmappingと全variant calling processに対するhard dataflow gateです。

以下は`v0.2.0`時点で未検証です。

- MultiQC統合はsynthetic fixtureのみで検証しています。real 20検体でのMultiQC再実行は未実施です。
- hard-filter thresholdの生物学的妥当性は未確立です。truth setがないため`FILTER=PASS`は「設定された規則を通過した」以上の意味を持たず、accuracy / precision / recallは主張しません。
- 30検体stageはコストと情報量の比較により明示的にskipしており、失敗ではなく未測定です。
- 51検体でGenomicsDBの50 + 1 batchingを実測しましたが、production pipelineへの反映と327検体full cohortは未実施です。`genomicsdb_batch_size=50`は初期運用値であり最適化値ではありません。
- BQSRは検証済みknown-sites未確立のため意図的に除外しています。
- production SLAとvariant call精度の優位性は保証しません。

## 次の開発課題

#44（GS matrix streaming）、#43（FILTER QC streaming）、#45（51検体Joint Genotyping benchmark）、#46（annotation感度）は完了済みです。過去の実測は各documentに保持しています。

後続の実装は#68（FASTA/prebuilt bundle検証）と#69（実行DAGへの採用戦略・資源plan・再開検証）です。#69のrun planは20検体E2Eと51検体targeted benchmarkを区別し、327検体NO-GOを維持します。新profileの実データ51検体replayと、資源・所要時間の保証は未確立です。詳しくは[`joint_execution_profile.md`](joint_execution_profile.md)を参照してください。
