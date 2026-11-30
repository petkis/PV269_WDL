version 1.0

workflow OrientAssemblyFast {
    input {
        File assembly_fasta
        File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
        String preset = "asm20"
    }

    call IndexReference {
        input:
            reference = reference_fasta,
            preset = preset
    }

    call SplitAssembly {
        input:
            assembly = assembly_fasta
    }

    scatter (contig in SplitAssembly.contigs) {
        call OrientContig {
            input:
                contig = contig,
                ref_index = IndexReference.ref_index,
                preset = preset
        }
    }

    call MergeResults {
        input:
            oriented_contigs = OrientContig.oriented_contig,
            summary_lines = OrientContig.summary_line
    }

    output {
        File oriented_fasta = MergeResults.result
        File orientation_summary = MergeResults.summary
    }
}

task IndexReference {
    input {
        File reference
        String preset
    }

    Int disk_gb = ceil(size(reference, "GB") * 3) + 20

    command <<<
        set -euo pipefail

        minimap2 -x "~{preset}" -t 8 -d ref.mmi "~{reference}"
    >>>

    output {
        File ref_index = "ref.mmi"
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        cpu: 8
        memory: "32 GB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}

task SplitAssembly {
    input {
        File assembly
    }

    Int disk_gb = ceil(size(assembly, "GB") * 2.5) + 10

    command <<<
        set -euo pipefail
        mkdir contigs

        awk '
            /^>/ {
                if (file != "") close(file)
                file = sprintf("contigs/%08d.fa", ++n)
            }
            file != "" { print > file }
        ' "~{assembly}"

        shopt -s nullglob
        contig_files=(contigs/*.fa)

        if [ ${#contig_files[@]} -eq 0 ]; then
            echo "Error: no sequences found in assembly" >&2
            exit 1
        fi
    >>>

    output {
        Array[File] contigs = glob("contigs/*.fa")
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}

task OrientContig {
    input {
        File contig
        File ref_index
        String preset
    }

    Int disk_gb = ceil(size(contig, "GB") * 3 +
                       size(ref_index, "GB") * 1.5) + 10

    command <<<
        set -euo pipefail

        minimap2 -x "~{preset}" -c --secondary=no -t 2 \
            "~{ref_index}" "~{contig}" > alignment.paf

        strand=$(awk '
            $5 == "+" { forward += $10 }
            $5 == "-" { reverse += $10 }
            END {
                if (reverse > forward)
                    print "reverse"
                else if (forward > reverse)
                    print "forward"
                else if (forward == 0)
                    print "unmapped"
                else
                    print "ambiguous"
            }
        ' alignment.paf)

        header=$(head -n 1 "~{contig}")
        id=$(echo "$header" | cut -c 2- | awk '{print $1}')

        if [ "$strand" = "reverse" ]; then
            echo "$header" > oriented_contig.fa

            tail -n +2 "~{contig}" | tr -d '\r\n' \
                | rev \
                | tr 'ACGTRYKMSWBDHVNacgtrykmswbdhvn' \
                     'TGCAYRMKSWVHDBNtgcayrmkswvhdbn' \
                | fold -w 80 \
                | awk '1' >> oriented_contig.fa
        else
            awk '1' "~{contig}" > oriented_contig.fa
        fi

        printf "%s\t%s\n" "$id" "$strand" > row.tsv
    >>>

    output {
        File oriented_contig = "oriented_contig.fa"
        String summary_line = read_string("row.tsv")
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        cpu: 4
        memory: "32 GB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}

task MergeResults {
    input {
        Array[File] oriented_contigs
        Array[String] summary_lines
    }

    Int disk_gb = ceil(size(oriented_contigs, "GB") * 2.5) + 10

    command <<<
        set -euo pipefail

        : > reoriented.fa

        while IFS= read -r file; do
            cat "$file" >> reoriented.fa
        done < "~{write_lines(oriented_contigs)}"

        printf "sequence\torientation\n" > summary.tsv
        cat "~{write_lines(summary_lines)}" >> summary.tsv
    >>>

    output {
        File result = "reoriented.fa"
        File summary = "summary.tsv"
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        cpu: 1
        memory: "4 GB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}
