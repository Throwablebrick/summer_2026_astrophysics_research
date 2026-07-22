#!/usr/bin/env python3
import sys
import os
from decimal import *

lines = []
for file in os.listdir():
    print(file)
    if file.endswith('.txt'):
        with open(file, 'r') as thing:
            lines = thing.read()
        lines = lines.split('\n')
        lines = lines[:-1]

        output = []
        for line in lines:
            first = line.split('  ')
            # print(first)
            output.append(f'{Decimal(first[0])*Decimal(10.0)},{first[1]}')

        with open(f'{file[:-4]}.csv', 'w') as thing:
            for line in output:
                thing.write(line+'\n')
