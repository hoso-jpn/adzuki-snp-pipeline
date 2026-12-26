# Apptainer / Singularity実行（Issue #75）

Dockerを使えないHPCや、ネットワークに出られない計算機で実行するための`apptainer`・`singularity` profileです。各processのcontainer指定は、Dockerと同じdigest固定のregistry参照（`<image>:<tag>@sha256:<digest>`）のままです。

| profile | 有効になる設定 | image cacheの場所 |
| --- | --- | --- |
| `apptainer` | `apptainer.enabled = true`、`apptainer.autoMounts = true`、`docker.enabled = false` | `NXF_APPTAINER_CACHEDIR`（または`apptainer.cacheDir`） |
| `singularity` | `singularity.enabled = true`、`singularity.autoMounts = true`、`docker.enabled = false` | `NXF_SINGULARITY_CACHEDIR`（または`singularity.cacheDir`） |

Dockerの`-u $(id -u):$(id -g)`（[docker_host_user_execution.md](docker_host_user_execution.md)）に相当する設定はありません。Apptainer/Singularityは起動したuserとしてtaskを実行します。

## ネットワークなしで実行する手順

1. **ネットワークに出られる計算機で**、pin済みimageをSIFとしてcacheへ作ります（Apptainerが必要です）。

   ```bash
   python3 bin/apptainer_images.py build --cache-dir /path/to/sif-cache
   # SingularityCEの場合
   python3 bin/apptainer_images.py build --cache-dir /path/to/sif-cache --executable singularity
   ```

   各imageについて`apptainer build <cache>/<file> docker://<image>@sha256:<digest>`を実行し、作ったSIFのSHA-256を`<cache>/apptainer_images.tsv`へ記録します。既にあるfileは作り直しません（`--rebuild`で作り直し）。

2. Nextflow 26.04.6と、`nextflow.config`が読み込むplugin `nf-schema@2.8.0`も用意します。pluginはネットワークのない計算機ではdownloadできず、`nextflow config`や`run`が`Plugin with id nf-schema not found`で止まります。接続できる計算機で`nextflow plugin install nf-schema@2.8.0`を実行し、`$NXF_HOME/plugins/nf-schema-2.8.0`（既定は`~/.nextflow/plugins/`）をコピーしてください。

3. このリポジトリはgit checkoutのままコピーします。run provenance manifestのため、未commitの変更やuntracked fileのないworking treeが必要です。

4. **実行する計算機で**、cacheがそろっていることをネットワークなしで確認します。

   ```bash
   python3 bin/apptainer_images.py verify --cache-dir /path/to/sif-cache
   ```

   全imageのfileがあり、記録したSHA-256と一致すれば`ok`を表示し、そうでなければ不足や不一致を列挙して終了コード1を返します。

5. 実行します。

   ```bash
   NXF_OFFLINE=true NXF_APPTAINER_CACHEDIR=/path/to/sif-cache \
     NXF_VER=26.04.6 nextflow run . -profile test,apptainer
   ```

   cacheに該当fileがあれば、Nextflowはimageをpullしません。fileが無い場合はpullを試み、ネットワークがなければそのtaskで失敗します。

## imageとSIFの対応

Nextflowはcache directoryの中で、registry参照の`:`と`/`を`-`に置き換え、`.img`を付けたfile名を探します。`bin/apptainer_images.py list`は、`modules/`・`subworkflows/`・`workflows/`・`main.nf`のcontainer指定と`conf/containers.config`から一覧を作るため、imageを更新するとこの一覧も自動で変わります。digestで固定されていないcontainer指定があると、`list`・`build`・`verify`は失敗します。

| image（digest固定） | cache内のfile名 |
| --- | --- |
| `broadinstitute/gatk:4.6.2.0@sha256:71b17ee42d149e8ec112603f5305c873ab60d93949ef8bb62a4fff85427f56fb` | `broadinstitute-gatk-4.6.2.0@sha256-71b17ee42d149e8ec112603f5305c873ab60d93949ef8bb62a4fff85427f56fb.img` |
| `community.wave.seqera.io/library/bwa-mem2_htslib_samtools:db98f81f55b64113@sha256:5ebd1290d9680195817ce75915b79ae2e608834c017824b7e2bc7b141509b242` | `community.wave.seqera.io-library-bwa-mem2_htslib_samtools-db98f81f55b64113@sha256-5ebd1290d9680195817ce75915b79ae2e608834c017824b7e2bc7b141509b242.img` |
| `python:3.12@sha256:dd4fe98ab39f91e936f8e7e7a65a3ce59ecfb11e32f9a125b3132779920ba7f7` | `python-3.12@sha256-dd4fe98ab39f91e936f8e7e7a65a3ce59ecfb11e32f9a125b3132779920ba7f7.img` |
| `quay.io/biocontainers/bcftools:1.24--h118bc1c_2@sha256:a3e0d3007ffe325c409b398f660840a3e7574d076219c6e82fc994ced87d47c3` | `quay.io-biocontainers-bcftools-1.24--h118bc1c_2@sha256-a3e0d3007ffe325c409b398f660840a3e7574d076219c6e82fc994ced87d47c3.img` |
| `quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0@sha256:374f4b910b4b04d32772fccd4cab1cdcd0758356856a960cfa8b1edebfd38c9f` | `quay.io-biocontainers-bwa-mem2-2.3--he70b90d_0@sha256-374f4b910b4b04d32772fccd4cab1cdcd0758356856a960cfa8b1edebfd38c9f.img` |
| `quay.io/biocontainers/fastp:1.3.6--h43da1c4_0@sha256:cbbe2402b6b6704df470d7d77dcb498eefd5bcd01f4c38be0ec69899e79ac134` | `quay.io-biocontainers-fastp-1.3.6--h43da1c4_0@sha256-cbbe2402b6b6704df470d7d77dcb498eefd5bcd01f4c38be0ec69899e79ac134.img` |
| `quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0@sha256:e194048df39c3145d9b4e0a14f4da20b59d59250465b6f2a9cb698445fd45900` | `quay.io-biocontainers-fastqc-0.12.1--hdfd78af_0@sha256-e194048df39c3145d9b4e0a14f4da20b59d59250465b6f2a9cb698445fd45900.img` |
| `quay.io/biocontainers/multiqc:1.35--pyhdfd78af_1@sha256:b65e3fe879df27b92334dda0fd987a6e21bdee09a2848551d4f287099a93b7ac` | `quay.io-biocontainers-multiqc-1.35--pyhdfd78af_1@sha256-b65e3fe879df27b92334dda0fd987a6e21bdee09a2848551d4f287099a93b7ac.img` |
| `quay.io/biocontainers/samtools:1.24--h9dcdb79_1@sha256:a130447589651ed09252aa95a5e4f4132942cdb54d835d81a04a9a930d656561` | `quay.io-biocontainers-samtools-1.24--h9dcdb79_1@sha256-a130447589651ed09252aa95a5e4f4132942cdb54d835d81a04a9a930d656561.img` |

`apptainer_images.tsv`のSHA-256は、そのcacheに作ったSIF fileを識別するための値です。同じdigestから別の機会に作ったSIFがbyte単位で一致することは確認していません。run manifest・GS panel manifestに記録されるcontainer identityは、Docker実行と同じregistry参照（digest）です。

## 検証状況

確認済み（Nextflow 26.04.6、Apptainer本体の代わりにcommandを記録するstubを使用）:

- digest付き参照に対してNextflowが探すcache file名が上表の規則どおりであること（`tests/bin/test_apptainer_images.py`に固定）
- cacheにfileがあればpullせず、そのfileで`apptainer exec`を呼ぶこと。`NXF_APPTAINER_CACHEDIR`がcacheの場所として使われること
- `task.container`がcache内のpathではなくregistry参照のままであること。したがって、host pathを拒否するmanifestのcontainer identity検査（`bin/manifest_utils.py`）に影響しません
- Singularityでも同じfile名と`task.container`になること
- `nextflow config -profile test,apptainer` / `test,singularity`で、それぞれ1つのengineだけが有効になりDockerが無効になること（CIの`tests/scripts/check_apptainer_profile.py`）

**未確認**: 実際のApptainer/SingularityCEで`-profile test,apptainer`を最後まで実行すること（開発環境にApptainerがないため）。各containerがApptainerの既定（`--no-home`など）で問題なく動くか、どのApptainer versionで動くかもまだ確認していません。
