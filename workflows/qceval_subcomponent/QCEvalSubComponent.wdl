version 1.0

# WDL Script to run just the QC Eval subcomponent of the BGWGS Pipeline

import "../../steps/VCFUtils.wdl"
import "../../steps/QCEval.wdl"
import "../../steps/Utilities.wdl"
import "../../steps/FileUtils.wdl"

workflow QCEvalSubComponent {
    input {
        # GCP project and Terra workspace for secret retrieval
        String gcp_project_id = "mgb-lmm-gcp-infrast-1651079146"
        String workspace_name
        # Orchestration utils docker
        String orchutils_docker_image = "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/orchutils:latest"
        # bcftools docker image
        String bcftools_docker_image = "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/bcftools:1.17"
        # subject, sample id and data location
        String subject_id
        String sample_id
        String sample_data_location

        Array[String] fetch_vcf_filter_keys = [subject_id, sample_id]
        Array[FileMatcher]? fetch_vcf_file_matchers
        Boolean fetch_files_verbose = false
        Int fetch_disk_size = 75

       # reference genome files
        String reference_build = "GRCh38"
        File ref_dict
        File ref_fasta
        File ref_fasta_index

        # vcf filter inputs
        File target_roi_bed = "gs://lmm-reference-data/roi/targetROI_hg38_2023_08_24_withCHR.bed"
        # qceval inputs
        String qceval_project_type = "BGE_DRAGEN_TP_BINNING"
        String qceval_docker_image = "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/qceval:20260521"
        File? thresholds = "gs://lmm-reference-data/annotation/pmeval/thresholds_20250912.tsv"
        File? difficult_to_map_regions = "gs://lmm-reference-data/annotation/pmeval/difficult_to_map_regions_20250912.tgz"
        # vcf filter inputs
        File target_roi_bed = "gs://lmm-reference-data/roi/targetROI_hg38_2023_08_24_withCHR.bed"
        # alamut inputs
        File alamut_db = "gs://lmm-reference-data/annotation/alamut/alamut_db-1.5-2022.01.12.db"
        File? alamut_fields_tsv
        String alamut_db_name = "alamut_db"
        String alamut_server = "a-ht-na.interactive-biosoftware.com"
        String alamut_port = "80"
        String alamut_user_secret_name = "alamut-batch-ini-user"
        Int alamut_queue_limit = 4
        String alamut_queue_folder = "gs://biofx-task-queue/alamut"
        Int alamut_queue_wait_limit_hrs = 16
        String alamut_docker_image = "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/alamut:20230630"
        Boolean alamut_save_working_files = false
        String alamut_anno_src_id = "228"
        String alamut_anno_min_age = "P6M"
        # qceval inputs
        String qceval_project_type = "BGE_DRAGEN_TP_BINNING"
        String qceval_docker_image = "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/qceval:20260521"
        File? thresholds = "gs://lmm-reference-data/annotation/pmeval/thresholds_20250912.tsv"
        File? difficult_to_map_regions = "gs://lmm-reference-data/annotation/pmeval/difficult_to_map_regions_20250912.tgz"
        # gnomad annotation inputs
        File gnomad_coverage_file = "gs://lmm-reference-data/annotation/gnomad/genomes.r3.0.1.coverage_targetROI-filtered.dedup.txt.gz"
        File gnomad_coverage_file_idx = "gs://lmm-reference-data/annotation/gnomad/genomes.r3.0.1.coverage_targetROI-filtered.dedup.txt.gz.tbi"
        Array[String] gnomad_headers = [ "##INFO=<ID=DP_gnomadG,Number=1,Type=Float,Description=\"Read depth of GnomAD Genome\">" ]
        String gnomad_column_list = "CHROM,POS,INFO/DP_gnomadG"
        # FAST loading inputs
        Boolean has_haploid_sites = false
        String sample_data_load_config_name = "Sample_vcf_BGE"
        String gnomad_data_load_config_name = "Coverage"
        String alamut_data_load_config_name = "Alamut"
        Array[String] fast_annotated_sample_data_regions
        Array[String]? fast_annotated_sample_data_scripts
        String fast_annotated_sample_data_saved_filter_name
        Int fast_data_load_wait_interval_secs = 300
        Int fast_data_load_wait_max_intervals = 144
        Int fast_adi_wait_interval_secs = 600
        Int fast_adi_wait_max_intervals = 144
        # Reporting steps
        String igvreport_docker_image = "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/igvreport:20230511"
        String fast_parser_image = "us-central1-docker.pkg.dev/mgb-lmm-gcp-infrast-1651079146/mgbpmbiofx/fastoutputparser:20250923"
        File portable_db_file = "gs://lmm-reference-data/annotation/gil_lmm/gene_info.db"
        String fast_parser_sample_type = "S"
        Array[File] igv_track_files = [ "gs://lmm-reference-data/annotation/ucsc/hg38/refGene_20231019.txt.gz" ]
        Array[File] igv_track_index_files = [ "gs://lmm-reference-data/annotation/ucsc/hg38/refGene_20231019.txt.gz.tbi" ]
    }

    # Fetch the VCF files from the storage location
    call FileUtils.FetchFilesTask as FetchVcf {
        input:
            data_location = sample_data_location,
            file_types = if defined(fetch_vcf_file_matchers) then [] else ["vcf"],
            recursive = false,
            file_match_keys = if defined(fetch_vcf_file_matchers) then [] else fetch_vcf_filter_keys,
            file_matchers = fetch_vcf_file_matchers,
            verbose = fetch_files_verbose,
            docker_image = orchutils_docker_image,
            gcp_project_id = gcp_project_id,
            workspace_name = workspace_name
    }

    File sample_vcf = select_first([FetchVcf.vcf])
    
    # Filter called VCF to target region
    call VCFUtils.FilterVCFWithBEDTask {
        input:
            input_vcf = sample_vcf,
            input_bed = target_roi_bed,
            output_basename = subject_id + "_" + sample_id + ".target",
            docker_image = "~{bcftools_docker_image}"
    }


    # The assignments at the end of the conditional block below ensure
    # that `ref_fasta` and `ref_fasta_index` are passed to
    # `QCEval.QCEvalTask` only when needed, avoiding unnecessary
    # localization--especially of `ref_fasta`, which is typically
    # large.  (Because these inputs have type `File`, they are
    # mandatory and cannot be omitted.  If passed directly to the
    # task, they would be localized unconditionally.  Assigning them
    # via a conditional block adds them to the task's inputs only when
    # needed.  In contrast, the other inputs specific to the
    # "BGE_DRAGEN_TP_BINNING" case--`thresholds` and
    # `difficult_to_map_regions`--have type `File?`, so they can
    # simply be left out when not needed; localization is not an issue
    # in this case.)

    if (qceval_project_type == "BGE_DRAGEN_TP_BINNING") {
      if (!(defined(thresholds) && defined(difficult_to_map_regions))) {
        call Utilities.FailTask as MissingQcevalBgeDragenTpBinningInputs {
            input:
                error_message = "Some inputs required for QCEval with qceval_project_type = \\\"~{qceval_project_type}\\\" are missing"
        }
      }
      File maybe_reference_fasta = ref_fasta
      File maybe_reference_fasta_fai = ref_fasta_index
    }

    # Annotate target VCF with QCEval INFO field
    call QCEval.QCEvalTask {
        input:
            input_vcf = FilterVCFWithBEDTask.output_vcf_gz,
            project_type = qceval_project_type,
            output_basename = subject_id + "_" + sample_id + ".qceval",
            reference_fasta = maybe_reference_fasta,
            reference_fasta_fai = maybe_reference_fasta_fai,
            thresholds_tsv = thresholds,
            regions_tgz = difficult_to_map_regions,
            docker_image = qceval_docker_image
    }

    # Pre-filter the VCF file to input to Alamut to remove
    #  variants that already have Alamut annotations
    call FASTUtils.FASTRemoveAlreadyAnnotatedFromVCFTask {
        input:
            input_vcf = FilterVCFWithBEDTask.output_vcf_gz,
            output_basename = subject_id + "_" + sample_id + ".alamutprefilter",
            reference_build = reference_build,
            annotation_source_id = alamut_anno_src_id,
            annotation_min_age = alamut_anno_min_age,
            gcp_project_id = gcp_project_id,
            workspace_name = workspace_name,
            docker_image = orchutils_docker_image
    }

    # Annotate target VCF with Alamut
    call AlamutBatch.AlamutBatchTask {
        input:
            input_vcf = FASTRemoveAlreadyAnnotatedFromVCFTask.output_vcf_gz,
            output_basename = subject_id + "_" + sample_id + ".alamut",
            alamut_db = alamut_db,
            alamut_fields_tsv = alamut_fields_tsv,
            alamut_db_name = alamut_db_name,
            alamut_server = alamut_server,
            alamut_port = alamut_port,
            reference_build = reference_build,
            gcp_project_id = gcp_project_id,
            alamut_user_secret_name = alamut_user_secret_name,
            alamut_queue_limit = alamut_queue_limit,
            alamut_queue_folder = alamut_queue_folder,
            alamut_queue_wait_limit_hrs = alamut_queue_wait_limit_hrs,
            docker_image = alamut_docker_image,
            output_working_files = alamut_save_working_files
    }

    # Annotated target VCF with Gnomad coverage
    if (do_gnomad) {
        call VCFUtils.AnnotateVCFTask as AnnotateGnomadTask {
            input:
                input_vcf = FilterVCFWithBEDTask.output_vcf_gz,
                output_basename = subject_id + "_" + sample_id + ".gnomad",
                annotations_file = gnomad_coverage_file,
                annotations_idx_file = gnomad_coverage_file_idx,
                headers_file = write_lines(gnomad_headers),
                column_list = gnomad_column_list,
                docker_image = "~{bcftools_docker_image}"
        }
    }

    # Load sample data to FAST
    call FASTUtils.FASTDataLoadTask as QCEvalLoadTask {
        input:
            reference_build = reference_build,
            vcf_file = QCEvalTask.output_vcf_gz,
            has_haploid_sites = has_haploid_sites,
            sample_data_name = subject_id + "_" + sample_id + "_" + fast_annotated_sample_data_saved_filter_name,
            lab_batch_name = sample_id,
            data_load_config_name = sample_data_load_config_name,
            data_load_target = "SAMPLE_DATA",
            annotation_record_ts = "now",
            gcp_project_id = gcp_project_id,
            workspace_name = workspace_name,
            docker_image = orchutils_docker_image
    }

    # Load Alamut annotations to FAST
    call FASTUtils.FASTDataLoadTask as AlamutLoadTask {
        input:
            reference_build = reference_build,
            vcf_file = AlamutBatchTask.output_vcf_gz,
            has_haploid_sites = has_haploid_sites,
            data_load_config_name = alamut_data_load_config_name,
            data_load_target = "ANNOTATION_DATA",
            merge_strategy = "MERGE",
            annotation_record_ts = "now",
            gcp_project_id = gcp_project_id,
            workspace_name = workspace_name,
            docker_image = orchutils_docker_image
    }

    # Load Gnomad annotations to FAST
    if (defined(AnnotateGnomadTask.output_vcf_gz)) {
        call FASTUtils.FASTDataLoadTask as GnomadLoadTask {
            input:
                reference_build = reference_build,
                vcf_file = select_first([AnnotateGnomadTask.output_vcf_gz]),
                has_haploid_sites = has_haploid_sites,
                data_load_config_name = gnomad_data_load_config_name,
                data_load_target = "ANNOTATION_DATA",
                merge_strategy = "MERGE",
                annotation_record_ts = "now",
                gcp_project_id = gcp_project_id,
                workspace_name = workspace_name,
                docker_image = orchutils_docker_image
        }
    }

    # Wait for up to 12 hours data loads to complete
    call FASTUtils.FASTWaitForDataLoadsTask {
        input:
            data_load_ids = select_all([QCEvalLoadTask.data_load_id, AlamutLoadTask.data_load_id, GnomadLoadTask.data_load_id]),
            check_interval_secs = fast_data_load_wait_interval_secs,
            max_checks = fast_data_load_wait_max_intervals,
            gcp_project_id = gcp_project_id,
            workspace_name = workspace_name,
            docker_image = orchutils_docker_image
    }
    if (FASTWaitForDataLoadsTask.wait_result.total != FASTWaitForDataLoadsTask.wait_result.completed) {
        call Utilities.FailTask as DataLoadTimeout {
            input:
                error_message = "One or more FAST data loads did not complete within allotted time"
        }
    }
    if (FASTWaitForDataLoadsTask.wait_result.total != FASTWaitForDataLoadsTask.wait_result.succeeded) {
        call Utilities.FailTask as DataLoadFailure {
            input:
                error_message = "One or more FAST data loads did not succeed"
        }
    }

    # Create annotated sample data
    if (FASTWaitForDataLoadsTask.wait_result.total == FASTWaitForDataLoadsTask.wait_result.succeeded) {

        # Wait up to 24 hours for annotation data initialization to complete
        call FASTUtils.FASTWaitForADITask {
            input:
                check_interval_secs = fast_adi_wait_interval_secs,
                max_checks = fast_adi_wait_max_intervals,
                gcp_project_id = gcp_project_id,
                workspace_name = workspace_name,
                docker_image = orchutils_docker_image
        }
        if (FASTWaitForADITask.num_pending >= 1) {
            call Utilities.FailTask as ADINotComplete {
                input:
                    error_message = "FAST annotation data initialization did not complete within allotted time"
            }
        }
        if (FASTWaitForADITask.num_pending <= 0) {
            # Create annotated sample data
            call FASTUtils.FASTCreateAnnotatedSampleDataTask {
                input:
                    annotated_sample_data_name = subject_id + "_" + sample_id + "_" + fast_annotated_sample_data_saved_filter_name,
                    sample_data_names_and_labels = [subject_id + "_" + sample_id + "_" + fast_annotated_sample_data_saved_filter_name],
                    region_names_and_masks = fast_annotated_sample_data_regions,
                    scripts = fast_annotated_sample_data_scripts,
                    saved_filter_name = fast_annotated_sample_data_saved_filter_name,
                    gcp_project_id = gcp_project_id,
                    workspace_name = workspace_name,
                    docker_image = orchutils_docker_image
            }

            # Wait up to 6 hours for annotated sample data to complete
            call FASTUtils.FASTWaitForAnnotatedSampleDataTask {
                input:
                    annotated_sample_data_name = FASTCreateAnnotatedSampleDataTask.annotated_sample_data_name_output,
                    check_interval_secs = 300,
                    max_checks = 72,
                    gcp_project_id = gcp_project_id,
                    workspace_name = workspace_name,
                    docker_image = orchutils_docker_image
            }
            if (FASTWaitForAnnotatedSampleDataTask.wait_result.total != FASTWaitForAnnotatedSampleDataTask.wait_result.completed) {
                call Utilities.FailTask as AnnotatedSampleTimeout {
                    input:
                        error_message = "FAST annotated sample data creation did not complete within allotted time"
                }
            }
            if (FASTWaitForAnnotatedSampleDataTask.wait_result.total != FASTWaitForAnnotatedSampleDataTask.wait_result.succeeded) {
                call Utilities.FailTask as AnnotatedSampleFailure {
                    input:
                        error_message = "FAST annotated sample data creation did not succeed"
                }
            }

            if (FASTWaitForAnnotatedSampleDataTask.wait_result.total == FASTWaitForAnnotatedSampleDataTask.wait_result.succeeded) {
                call FASTUtils.FASTExportAnnotatedSampleDataTask {
                    input:
                        annotated_sample_data_name = FASTCreateAnnotatedSampleDataTask.annotated_sample_data_name_output,
                        format = "TXT",
                        output_basename = FASTCreateAnnotatedSampleDataTask.annotated_sample_data_name_output + ".fastexport",
                        gcp_project_id = gcp_project_id,
                        workspace_name = workspace_name,
                        docker_image = orchutils_docker_image
                }
                call FASTOutputParser.FASTOutputParserTask {
                    input:
                        fast_output_file = FASTExportAnnotatedSampleDataTask.output_file,
                        sample_type = fast_parser_sample_type,
                        reference_build = reference_build,
                        oms_query = "Y",
                        portable_db_file = portable_db_file,
                        report_basename = FASTCreateAnnotatedSampleDataTask.annotated_sample_data_name_output,
                        gcp_project_id = gcp_project_id,
                        workspace_name = workspace_name,
                        fast_parser_image = fast_parser_image
                }
                if (defined(FASTOutputParserTask.parsed_report)) {
                    call IgvReport.IgvReportFromParsedFASTOutputTask {
                        input:
                            bam_cram = sample_bam,
                            bai_crai = sample_bai,
                            parsed_fast_output = select_first([FASTOutputParserTask.parsed_report]),
                            output_basename = FASTCreateAnnotatedSampleDataTask.annotated_sample_data_name_output + ".igvreport",
                            ref_fasta = ref_fasta,
                            ref_fasta_index = ref_fasta_index,
                            track_files = igv_track_files,
                            track_index_files = igv_track_index_files,
                            docker_image = igvreport_docker_image
                    }
                }
                call BgwgsFASTSummaryTask {
                    input:
                        subject_id = subject_id,
                        sample_id = sample_id,
                        fast_annotated_sample_data_regions = fast_annotated_sample_data_regions,
                        fast_annotated_sample_data_saved_filter_name = fast_annotated_sample_data_saved_filter_name
                }
            }
        }
    }

    output {

        # filtered VCF
        File target_vcf_gz = FilterVCFWithBEDTask.output_vcf_gz
        # annotated VCFs
        File alamut_vcf_gz = AlamutBatchTask.output_vcf_gz
        File qceval_vcf_gz = QCEvalTask.output_vcf_gz
        File? gnomad_vcf_gz = AnnotateGnomadTask.output_vcf_gz
        # FAST export file
        File? fast_export_file = FASTExportAnnotatedSampleDataTask.output_file
        # FAST summary file
        File? fast_summary_file = BgwgsFASTSummaryTask.fast_summary_file
        File? fast_summary_xlsx = BgwgsFASTSummaryTask.fast_summary_xlsx
        # IGV report
        File? igv_report = IgvReportFromParsedFASTOutputTask.igv_report
        # FAST Parsed output and NVA report
        File? fast_parsed_output = FASTOutputParserTask.parsed_report
        File? nva_report = FASTOutputParserTask.nva_report
    }
}

task BgwgsFASTSummaryTask {
    input {
        String subject_id
        String sample_id
        Array[String]? fast_annotated_sample_data_regions
        String fast_annotated_sample_data_saved_filter_name
    }

    command <<<
        summary_file="~{subject_id}_~{sample_id}_~{fast_annotated_sample_data_saved_filter_name}_FAST_summary.txt"

        printf "PM_number\tSaved_filter\tRegions\n" >> "${summary_file}"
        printf "%s\t%s\t%s\n" "~{subject_id}" "~{fast_annotated_sample_data_saved_filter_name}" "~{sep=',' fast_annotated_sample_data_regions}" >> "${summary_file}"

        pip install openpyxl
        python -c 'import openpyxl
wb = openpyxl.Workbook()
ws = wb.active
ws.cell(row=1, column=1).value = "PM_number"
ws.cell(row=1, column=2).value = "Saved_filter"
ws.cell(row=1, column=3).value = "Regions"
ws.cell(row=2, column=1).value = "~{subject_id}"
ws.cell(row=2, column=2).value = "~{fast_annotated_sample_data_saved_filter_name}"
ws.cell(row=2, column=3).value = "~{sep=',' fast_annotated_sample_data_regions}"
wb.save("~{subject_id}_~{sample_id}_~{fast_annotated_sample_data_saved_filter_name}_FAST_summary.xlsx")'
    >>>

    runtime {
        docker: "python:3.10"
    }

    output {
        File fast_summary_file = subject_id + "_" + sample_id + "_" + fast_annotated_sample_data_saved_filter_name + "_FAST_summary.txt"
        File fast_summary_xlsx = subject_id + "_" + sample_id + "_" + fast_annotated_sample_data_saved_filter_name + "_FAST_summary.xlsx"
    }
}