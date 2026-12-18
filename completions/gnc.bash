# Bash completion for GNC
_gnc_complete() {
    local cur="${COMP_WORDS[COMP_CWORD]}"
    if [[ ${COMP_CWORD} -eq 1 ]]; then
        local cmds="pack unpack c d cf df verify append list sizes composition gaps qc stats pangenome sfs window regions paf gfa dist ani tree cluster fst ld markers gwas vcf twobit faidx consensus search pcr slice bed subset coverage sketch compare qbench --version --help"
        COMPREPLY=( $(compgen -W "${cmds}" -- "${cur}") )
        return 0
    fi
    if [[ $cur == --* ]]; then
        local opts="--out --zero-decode"
        case "${COMP_WORDS[1]}" in
            pack) opts+=" --index" ;;
            faidx) opts+=" --twobit --region-file --all" ;;
            bed) opts+=" --twobit --rec --all --by-name" ;;
            c|cf|append) opts="--max --index --no-panel" ;;
        esac
        COMPREPLY=( $(compgen -W "$opts" -- "$cur") )
        return 0
    fi
    local entry
    COMPREPLY=()
    while IFS= read -r entry; do COMPREPLY+=("$entry"); done < <(compgen -f -- "$cur")
}
complete -F _gnc_complete gnc
