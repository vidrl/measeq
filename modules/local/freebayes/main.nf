process FREEBAYES {
    label 'process_medium'
    tag "${meta.id}"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/freebayes:1.3.9--hbefcdb2_1' :
        'biocontainers/freebayes:1.3.9--hbefcdb2_1' }"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(reference)

    output:
    tuple val(meta), path("${meta.id}.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    freebayes \\
        -b $bam \\
        -f $reference \\
        -p 1 \\
        -C 1 \\
        -F ${params.min_alt_fraction_freeabyes} \\
        --pooled-continuous \\
        --min-coverage 5 \\
        --standard-filters \\
        | sed s/QR,Number=1,Type=Integer/QR,Number=1,Type=Float/ > ${meta.id}.vcf

    # Versions #
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        freebayes: \$(echo \$(freebayes --version 2>&1) | sed 's/version:\s*//g')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.vcf

    # Versions #
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        freebayes: \$(echo \$(freebayes --version 2>&1) | sed 's/version:\s*//g')
    END_VERSIONS
    """
}

// ============================================================================
// measles_qwen4_speed : depth-adaptive, overlap-padded scatter-gather FreeBayes
//   MAKE_REGIONS      -> per sample, pick N regions (1/4/8) from BAM size; emit
//                        padded call-region + disjoint core-region bounds
//   FREEBAYES_REGION  -> call on the PADDED region, trim VCF to the disjoint CORE
//   FREEBAYES_CONCAT  -> bcftools concat the disjoint cores into one VCF
// ============================================================================

process MAKE_REGIONS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/freebayes:1.3.9--hbefcdb2_1' :
        'biocontainers/freebayes:1.3.9--hbefcdb2_1' }"

    input:
    tuple val(meta), path(bam), path(fai)

    output:
    path "regions.tsv", emit: regions

    script:
    """
    sz=$(stat -c %s "$bam" 2>/dev/null || wc -c < "$bam")
    awk -v rid="${meta.id}" -v sz="$sz" -v pad=${params.freebayes_overlap_pad ?: 150} -v lo=${params.freebayes_split_min_bytes ?: 100000000} -v mid=${params.freebayes_split_mid_bytes ?: 500000000} -v force=${params.freebayes_regions ?: 0} 'BEGIN{OFS="\\t"; B[1]=""; B[2]="7235"; B[4]="3390 7235 11000"; B[8]="3390 4859 7235 9196 11000 12800 14300"; B[9]="1700 3390 4859 7235 9196 11000 12800 14300"} { cname=\$1; len=\$2; if (force+0>0) n=force+0; else if (sz+0<lo+0) n=1; else if (sz+0<mid+0) n=4; else n=8; if (!(n in B)) n=8; nb=split(B[n],bs," "); prev=1; k=0; for(i=1;i<=nb;i++){ b=bs[i]+0; if(b>len)b=len; if(b>=prev){ s=prev; e=b; ps=s-pad; if(ps<1)ps=1; pe=e+pad; if(pe>len)pe=len; print rid,cname,k,s,e,ps,pe; k++; prev=e+1 } } if(prev<=len){ s=prev; e=len; ps=s-pad; if(ps<1)ps=1; pe=e+pad; if(pe>len)pe=len; print rid,cname,k,s,e,ps,pe; k++ } }' "$fai" > regions.tsv
    """
}

process FREEBAYES_REGION {
    tag "${meta.id}_${idx}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/freebayes:1.3.9--hbefcdb2_1' :
        'biocontainers/freebayes:1.3.9--hbefcdb2_1' }"

    input:
    tuple val(meta), path(bam), path(bai), path(reference), val cname, val idx, val cs, val ce, val ps, val pe

    output:
    tuple val(meta), path("${meta.id}.part${idx}.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    freebayes \\
        -b $bam \\
        -f $reference \\
        -t ${cname}:${ps}-${pe} \\
        -p 1 \\
        -C 1 \\
        -F ${params.min_alt_fraction_freeabyes} \\
        --pooled-continuous \\
        --min-coverage 5 \\
        --standard-filters \\
        > ${meta.id}.part${idx}.raw.vcf

    # Trim to the disjoint core so merged regions never overlap / duplicate
    awk 'BEGIN{OFS="\\t"} /^#/{print; next} ($1=="${cname}" && $2>=${cs} && $2<=${ce}){print}' ${meta.id}.part${idx}.raw.vcf > ${meta.id}.part${idx}.vcf

    # Versions #
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        freebayes: \$(echo \$(freebayes --version 2>&1) | sed 's/version:\s*//g')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.part${idx}.vcf
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        freebayes: \$(echo \$(freebayes --version 2>&1) | sed 's/version:\s*//g')
    END_VERSIONS
    """
}

process FREEBAYES_CONCAT {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0' :
        'biocontainers/bcftools:1.20--h8b25389_0' }"

    input:
    tuple val(meta), path(parts)

    output:
    tuple val(meta), path("${meta.id}.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    """
    bcftools concat --allow-overlaps -O v -o ${meta.id}.vcf \$(ls ${meta.id}.part*.vcf | sort -V)

    # Versions #
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | sed 's/bcftools //;s/ .*\$//')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.vcf
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | sed 's/bcftools //;s/ .*\$//')
    END_VERSIONS
    """
}
