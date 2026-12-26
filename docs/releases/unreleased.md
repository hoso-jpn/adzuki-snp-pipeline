# Unreleased

次のversionを切る際のrelease notes素材です。`v0.2.0`以降にmergeされた、release notesへ
載せるべき変更を記録します。versionを切る時点で`docs/releases/<version>.md`へ取り込みます。

## Runtime behaviour

- `-profile apptainer` / `-profile singularity`を追加しました。container指定はDockerと同じ
  digest固定のregistry参照のままで、run manifest・GS panel manifestのcontainer identityも
  変わりません。`bin/apptainer_images.py`でpin済みimageからSIF cacheを作り（`build`）、
  ネットワークなしでそろっていることを確認できます（`verify`）。実際のApptainerでの
  `-profile test,apptainer`の通し実行は未確認です。手順は
  [`../apptainer.md`](../apptainer.md)を参照してください。(Issue #75)
- Docker実行のcontainer taskが、container内rootではなく起動したhost user
  (`-u $(id -u):$(id -g)`) として実行されるようになりました。work directoryへ書かれる
  fileが実行ユーザー所有になり、失敗runや`.nf-test`作業データを通常権限で回収できます。
  `docker`と`docker_amd64`の双方に適用され、`docker_amd64`では`--platform linux/amd64`と
  併存します。MULTIQCのcontainer絶対staging root `/multiqc` は、published provenanceの
  source path契約を維持したままtmpfs mountで書き込み可能にしています。scientific
  semantics、threshold、schema、artifact naming、pin済みtool/container version、resource
  policyは変更していません。実行契約・検証内容・既知の制約は
  [`../docker_host_user_execution.md`](../docker_host_user_execution.md)を参照してください。
  既に存在するroot所有artifactの回収はこの変更の対象外です。(Issue #51)
## Joint Genotyping execution follow-up (#68 / #69)

- Reference FASTA/FAI/M5 and controlled BWA index bundle validation gates mapping.
- Header-validated sample-name-map and reference-ordered window strategy enter the DAG.
- Research execution plan, explicit resource scope, stopped-cache integrity tooling,
  and synthetic failure/resume regressions are added.
- On `-resume` the free-space shortfall is recorded as advisory
  (`storage_check: advisory_on_resume`) rather than blocking; a fresh run still blocks.
- The plan blocks a launch memory budget above host `MemTotal`. Pass `joint_*`
  resource params on the CLI or via `-params-file`; profiles that change them must
  restate `executor.memory` and `maxForks` (as `conf/test.config` does).
- New-profile 51-sample real replay and any service-level guarantee remain unestablished;
  327-sample NO-GO is unchanged. Earlier #45 measurements are not relabeled.

## Repository rename

- Repositoryを`adzuki-snp-pipeline`から`crop-variant-pipeline`へ改名しました。
  `nextflow.config`の`manifest`（`name` / `homePage` / `description`）、`CITATION.cff`、
  parameter / samplesheet schemaの`$id`と`title`を新名称へ更新しています。対象は
  二倍体作物で、アズキは検証済みの実例です。workflow file・process名・workflow
  identifier（`ADZUKI_SNP_PIPELINE`）、scientific semantics、schema、artifact naming、
  thresholdは変更していません。`v0.2.0`は旧名称でreleaseされたため、その文書は
  そのまま保持します。
