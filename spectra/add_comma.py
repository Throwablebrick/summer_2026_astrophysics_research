#!/usr/bin/env python3
import sys

lines = []
with open(sys.argv[1], 'r') as file:
    lines = file.read()
lines = lines.split('\n')
lines = lines[:-1]

output = []
for line in lines:
    first = line.split(' ')
    output.append(f'{first[0]},{first[1]}')

with open('output.txt', 'w') as file:
    for line in output:
        file.write(line+'\n')
