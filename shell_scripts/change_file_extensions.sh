#!/bin/bash

if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <old_extension> <new_extension>"
  exit 1
fi

current_ext=$1
new_ext=$2

for file in *${current_ext}; do
  # Check if the file exists before renaming
  if [ -e "$file" ]; then
    # Rename the file by replacing '.fa' with '.fna'
    new_name="${file%.$current_ext}.$new_ext"
    
    mv "$file" "$new_name"
    echo "Renamed: $file to $new_name"
  else
    echo "File not found: $file"
  fi
done