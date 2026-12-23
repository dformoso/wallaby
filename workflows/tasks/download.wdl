version 1.0

import "structs/compute.wdl"

task srr {
    input {
        String srr
        String sample
        Float sampling_factor
        Resources resources
    }

    command <<<
        prefetch ~{srr} --max-size 100G
        fasterq-dump -c 4000MB -b 4000MB -m 4000MB --split-files --threads ~{resources.cpu} ~{srr}
        if [ "~{sample}" = "true" ]; then
            seqtk sample -s 11 "~{srr}_1.fastq" ~{sampling_factor} > "~{srr}_1_sampled.fastq"
            seqtk sample -s 11 "~{srr}_2.fastq" ~{sampling_factor} > "~{srr}_2_sampled.fastq"
            rm -rf ~{srr}/
            rm -rf "~{srr}_1.fastq"
            rm -rf "~{srr}_2.fastq"
            mv "~{srr}_1_sampled.fastq" "~{srr}_1.fastq"
            mv "~{srr}_2_sampled.fastq" "~{srr}_2.fastq"
        fi
    >>>

    output {
        File out_1 = "~{srr}_1.fastq"
        File out_2 = "~{srr}_2.fastq"
    }

    runtime {
        continueOnReturnCode: false
        cpu: resources.cpu
        memory: resources.memory_gb
        docker: "dformoso/wallaby-tools:2026.12"
        disks: resources.disks
        zones: resources.zones
        preemptible: resources.preemptible
        maxRetries: resources.maxRetries
    }
}