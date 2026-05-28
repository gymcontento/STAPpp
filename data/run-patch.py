'''
Author: gymcontento herry996341591@gmail.com
Date: 2026-05-22 23:39:46
LastEditors: gymcontento herry996341591@gmail.com
LastEditTime: 2026-05-23 00:28:56
FilePath: \STAPpp\data\run-patch.py
Description: 

Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
'''
import os
import verify
import sys


def run(name):
    root = os.path.dirname(os.path.abspath(__file__)) + os.sep + name + os.sep
    res = os.system(sys.argv[1] + ' %spatch.dat > nul' % root)
    if res:
        print('running for patch.dat for element %s failed!' % name)
        sys.exit(1)

    res = verify.verify(name)
    if res:
        print('patch test for element %s passed.' % name)
    else:
        print('patch test failed for element %s!' % name)
        sys.exit(1)


def main():
    # run('T3')
    # run('4Q')
    run('8H')
    # run('beam')
    # run('plate')
    # run('shell')
    # run('TimoEBMOD')
    # run("TimoSRINT")
    # run("9Q")
    # run("5Q")
    # print('patch test passed for all.')


if __name__ == '__main__':
    main()