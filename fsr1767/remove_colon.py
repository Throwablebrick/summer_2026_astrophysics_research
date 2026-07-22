#!/usr/bin/env python3
import sys

lines = []
with open(sys.argv[1], 'r') as file:
    lines = file.read()
lines = lines.split('\n')
lines = lines[:-1]

output = []
for line in lines:
    first = line.split(',')
    second = first[0].split(":")
    if not int(second[2][5]) < 5:
        second[2] = second[2][:4] + str(int(second[2][4])+1)
    second[2] = second[2][:5]
    third = first[1].split(':')
    output.append(second[0]+' '+second[1]+' '+second[2]+' '+third[0]+' '+third[1]+' '+third[2])

with open('output.txt', 'w') as file:
    for line in output:
        file.write(line+'\n')
