process COUNT_LINES {
    debug true

    input:
    path input_file

    script:
    """
    echo "Processing file: $input_file"
    wc -l < $input_file
    """
}
