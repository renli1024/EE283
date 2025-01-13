wget https://wfitch.bio.uci.edu/~tdlong/problem1.tar.gz
tar -xvf problem1.tar.gz
rm problem1.tar.gz

# output results
echo -e "\n---output---"
gawk 'NR==10 {print "f.txt 10th line:", $0}' problem1/f.txt
gawk 'NR==10 {print "p.txt 10th line:", $0}' problem1/p.txt