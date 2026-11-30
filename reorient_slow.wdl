version 1.0

workflow OrientAssemblySlow {
    input {
        File assembly_fasta
        File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
        String preset = "asm20"
    }

    call OrientSequences {
        input:
            assembly = assembly_fasta,
            reference = reference_fasta,
            preset = preset
    }

    output {
        File oriented_fasta = OrientSequences.result
        File orientation_summary = OrientSequences.summary
    }
}

task OrientSequences {
    input {
        File assembly
        File reference
        String preset
    }

    Int disk_gb = ceil(size(assembly, "GB") * 3 +
                       size(reference, "GB") * 2) + 20

    command <<<
        set -euo pipefail

        # Align the assembly to the reference genome
        minimap2 -x "~{preset}" -c --secondary=no -t 8 \
            "~{reference}" "~{assembly}" > alignment.paf

        # Calculate strand support for each sequence
        awk '
            $5 == "+" { forward[$1] += $10 }
            $5 == "-" { reverse[$1] += $10 }
            { sequences[$1] = 1 }
            END {
                for (id in sequences) {
                    if (reverse[id] > forward[id])
                        strand = "reverse"
                    else if (forward[id] > reverse[id])
                        strand = "forward"
                    else
                        strand = "ambiguous"

                    print id "\t" strand
                }
            }
        ' alignment.paf > strands.tsv

        # Load orientation decisions
        declare -A orientations

        while read -r id strand; do
            orientations["$id"]=$strand
        done < strands.tsv

        # Split FASTA into individual sequences
        mkdir contigs

        awk '
            /^>/ {
                if (file != "") close(file)
                file = sprintf("contigs/%08d.fa", ++n)
            }
            file != "" { print > file }
        ' "~{assembly}"

        printf "sequence\torientation\n" > summary.tsv
        : > reoriented.fa

        # Check if assebly is not empty
        shopt -s nullglob
        contig_files=(contigs/*.fa)

        if [ ${#contig_files[@]} -eq 0 ]; then
            echo "Error: no sequences found in assembly" >&2
            exit 1
        fi

        # Process sequences one at a time
        for contig in "${contig_files[@]}"; do
            header=$(head -n 1 "$contig")
            id=$(echo "$header" | cut -c 2- | awk '{print $1}')
            strand=${orientations[$id]:-unmapped}

            if [ "$strand" = "reverse" ]; then
                echo "$header" >> reoriented.fa

                tail -n +2 "$contig" | tr -d '\r\n' \
                    | rev \
                    | tr 'ACGTRYKMSWBDHVNacgtrykmswbdhvn' \
                         'TGCAYRMKSWVHDBNtgcayrmkswvhdbn' \
                    | fold -w 80 \
                    | awk '1' >> reoriented.fa
            else
                cat "$contig" >> reoriented.fa
            fi

            printf "%s\t%s\n" "$id" "$strand" >> summary.tsv
        done
    >>>

    output {
        File result = "reoriented.fa"
        File summary = "summary.tsv"
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        cpu: 8
        memory: "64 GB"
        disks: "local-disk ~{disk_gb} SSD"
    }
}