#!/bin/bash
# określa ścieżki bezwzględne wszystkich katalogów obecnych w katalogu projekt_demo

set -euo pipefail

cd ~/analiza2026/cwiczenia01/projekt_demo      

for i in */                       
	do
                cd "$i"
	       pwd
	       cd ..
	done
