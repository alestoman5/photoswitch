# BS single pointy postupne, 1 job naraz (3 jadra)
export OMP_NUM_THREADS=1
for i in t*.inp; do /usr/local/bin/orca_6_1_1/orca $i > ${i%.inp}.out; done
