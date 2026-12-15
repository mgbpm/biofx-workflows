version 1.0

import "../../steps/FileUtils.wdl"
import "../../steps/Utilities.wdl"
#import v2.2.1
import "https://raw.githubusercontent.com/broadinstitute/warp/f0e6d797fef941c2cfea260a9dd0adcb8effe961/pipelines/broad/dna_seq/germline/joint_genotyping/reblocking/ReblockGVCF.wdl"
#import v2.1.12
#import "https://raw.githubusercontent.com/broadinstitute/warp/a4aa63170b09337a3612db6ea22e01b5b332bd54/pipelines/broad/dna_seq/germline/joint_genotyping/reblocking/ReblockGVCF.wdl"

# LocalizeReblockGVCFandPush.wdl

workflow LocalizeReblockGVCFandPush {
    input {
        # GCP project and Terra workspace for secret retrieval
        String gcp_project_id = "mgb-lmm-gcp-infrast-1651079146"
        String workspace_name
        
        # Orchestration utils docker
        String orchutils_docker_image = "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/orchutils:latest"

        # subject, sample id and data location
        String subject_id
        String sample_id
        String sample_data_location
        String rbgvcf_staging_bucket
        Array[String] fetch_gvcf_filter_keys = [subject_id]
        Array[FileMatcher]? fetch_gvcf_file_matchers
        Boolean fetch_files_verbose = false
        Int fetch_disk_size = 75

        # Reference genome files
        String reference_build = "GRCh38"
        File ref_dict
        File ref_fasta
        File ref_fasta_index
    }

    # Fetch GVCF
    call FileUtils.FetchFilesTask as FetchGVCF {
        input:
            data_location = sample_data_location,
            file_types = if defined(fetch_gvcf_file_matchers) then [] else ["g.vcf"],
            recursive = false,
            file_match_keys = if defined(fetch_gvcf_file_matchers) then [] else fetch_gvcf_filter_keys,
            file_matchers = fetch_gvcf_file_matchers,
            verbose = fetch_files_verbose,
            docker_image = orchutils_docker_image,
            gcp_project_id = gcp_project_id,
            workspace_name = workspace_name,
            disk_size = fetch_disk_size
    }

    # Validate that we got workable files from the data location
    if (!defined(FetchGVCF.vcf)) {
        call Utilities.FailTask as MissingGVCFFailure {
            input:
                error_message = "GVCF file not found in ~{sample_data_location}"
        }
    }
    if (defined(FetchGVCF.vcf) && !defined(FetchGVCF.vcf_index)) {
        call Utilities.FailTask as MissingIndexFailure {
            input:
                error_message = "Index file for GVCF " + basename(select_first([FetchGVCF.vcf])) + " not found"
        }
    }

    # Reblock gvcf 
    call ReblockGVCF.ReblockGVCF as Reblock {
        input:
            gvcf = select_first([FetchGVCF.vcf]),
            gvcf_index = select_first([FetchGVCF.vcf_index]),
            ref_dict = ref_dict,
            ref_fasta = ref_fasta,
            ref_fasta_index = ref_fasta_index,
            gvcf_file_extension = ".g.vcf.gz",
            cloud_provider = "gcp",
    }


    # Transfer rb.g.vcf to staging bucket
    call FileUtils.CopyFilesTask as CopyGVCFToBucket {
    input:
        source_location = Reblock.output_vcf,
        file_types = ["g.vcf.gz"],
        file_match_keys = [],
        file_matchers = [],
        target_location = rbgvcf_staging_bucket,
        flatten = false,
        recursive = true,
        verbose = true,
        docker_image = orchutils_docker_image,
        disk_size = 75,
        gcp_project_id = gcp_project_id,
        workspace_name = workspace_name,
    }

   #Transfer gvcf index to staging bucket
    call FileUtils.CopyFilesTask as CopyGVCFIndexToBucket {
    input:
        source_location = Reblock.output_vcf_index,
        file_types = ["g.vcf.gz.tbi"],
        file_match_keys = [],
        file_matchers = [],
        target_location = rbgvcf_staging_bucket,
        flatten = false,
        recursive = true,
        verbose = true,
        docker_image = orchutils_docker_image,
        disk_size = 75,
        gcp_project_id = gcp_project_id,
        workspace_name = workspace_name,
    }

    output {
        # ReblockGVCF outputs
        File rb_vcf = Reblock.output_vcf
        File rb_vcf_index = Reblock.output_vcf_index
    }

    meta {
        allowNestedInputs: true
    }
}





