# Localize Reblock GVCF and Push Workflow

The Localize Reblock GVCF and Push Workflow fetches a GVCF for a subject/sample, reblocks it with
Broad's ReblockGVCF workflow (WARP v2.2.1), and copies the reblocked GVCF and index to a GCP
staging bucket.

## Input Parameters

| Type | Name | Req'd | Description | Default Value |
| :--- | :--- | :---: | :--- | :--- |
| String | gcp_project_id | No | GCP project used to retrieve workspace connection information and secrets | "mgb-lmm-gcp-infrast-1651079146" |
| String | workspace_name | Yes | Terra workspace name used to retrieve storage location connection information | |
| String | orchutils_docker_image | No | Docker image used for GVCF fetching and copying | "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/orchutils:latest" |
| String | subject_id | Yes | Subject identifier used as the default GVCF path filter | |
| String | sample_id | Yes | Sample identifier associated with the GVCF; currently retained as workflow metadata and not used by the GVCF fetch filter | |
| String | sample_data_location | Yes | Cloud storage location containing the source GVCF | |
| String | rbgvcf_staging_bucket | Yes | GCP bucket location to receive the reblocked GVCF and index | |
| Array[String] | fetch_gvcf_filter_keys | No | Strings that must appear in the fetched GVCF path | [subject_id] |
| Array[FileMatcher]? | fetch_gvcf_file_matchers | No | Custom file matching rules for locating the GVCF; replaces the default file-type and filter-key matching | |
| Boolean | fetch_files_verbose | No | If true, generate verbose output for file fetching | false |
| Int | fetch_disk_size | No | Disk size in GB allocated to the GVCF fetch task | 75 |
| String | reference_build | No | Reference genome build name | "GRCh38" |
| File | ref_dict | Yes | Reference genome dict file | |
| File | ref_fasta | Yes | Reference genome FASTA file | |
| File | ref_fasta_index | Yes | Reference genome FASTA index file | |

## Processing

1. Fetches a GVCF non-recursively from `sample_data_location`.
2. By default, matches files with type `g.vcf` and requires `subject_id` to appear in the file path.
   Custom `fetch_gvcf_file_matchers` take precedence over default file-type and filter-key matching.
3. Fails with a workflow error if no GVCF is found or if the matching GVCF has no index.
4. Runs the WARP ReblockGVCF workflow with the fetched GVCF, GVCF index, and GRCh38 reference files.
5. Copies the reblocked GVCF and `.g.vcf.gz.tbi` index to `rbgvcf_staging_bucket`.

## Output Parameters

| Type | Name | When | Description |
| :--- | :--- | :--- | :--- |
| File | rb_vcf | On successful reblocking | Reblocked GVCF file |
| File | rb_vcf_index | On successful reblocking | Index for the reblocked GVCF file |

## ReblockGVCF Reference

Reblocking is performed with WARP ReblockGVCF v2.2.1:

`https://raw.githubusercontent.com/broadinstitute/warp/f0e6d797fef941c2cfea260a9dd0adcb8effe961/pipelines/broad/dna_seq/germline/joint_genotyping/reblocking/ReblockGVCF.wdl`
