#!/bin/bash
# Purpose: iterate over all numerically named subdirectories in the current directory,
#          extract the tar.gz archives inside them, and record the absolute paths of
#          every file named file.root into an output file.

output_file="extracted_files.txt"   # output file name
target_filename="SkimmedTree_UpdatednSigmaAndExpdEdx_Single_LHC25aj_apass3"         # file name to look for (adjust as needed)

# Clear the output file
> "$output_file"

# Iterate over every directory whose name starts with a digit
for dir in [0-9]*/; do
    run_dir=${dir%/}
    echo "Processing: $run_dir"

    cd "$run_dir" 2>/dev/null || { echo "Cannot reach $run_dir. Skipped"; continue; }

    
    tar_file=$(ls *.tar.gz 2>/dev/null | head -n1)
    if [ -z "$tar_file" ]; then
        echo "Warning: Cannot find tar.gz in $run_dir . Skipped"
        cd ..
        continue
    fi

    # Check whether the target file already exists (any matching file.root is enough)
    if ! find . -name "$target_filename" -type f | grep -q .; then
        echo "Extracting $tar_file ..."
        tar -xzf "$tar_file"
        if [ $? -ne 0 ]; then
            echo "Error: Extract $tar_file failed"
            cd ..
            continue
        fi
    else
        echo "$target_filename already exist"
    fi

    
    # Find all matching files (usually only one; take the first)
    found_files=$(find . -name "${target_filename}*" -type f)
    if [ -n "$found_files" ]; then
        while IFS= read -r file; do
            abs_path=$(realpath "$file" 2>/dev/null || readlink -f "$file")
            echo "$abs_path" >> "../$output_file"
            echo "Recording: $abs_path"
        done <<< "$found_files"
    else
        echo "Warning: Cannot find $target_filename in $run_dir"
    fi

    cd ..
done

echo "Completed.Written to $output_file"
