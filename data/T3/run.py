'''
Author: gymcontento herry996341591@gmail.com
Date: 2026-05-23 22:35:46
LastEditors: gymcontento herry996341591@gmail.com
LastEditTime: 2026-05-23 22:35:55
FilePath: \STAPpp\data\T3\run.py
Description: 

Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
'''
import os
import re
import shutil

PATH = 'convergence rate data'

if os.path.exists(PATH):
    shutil.rmtree(PATH)

import genDat
genDat.main()

ns = []
for f in os.listdir(PATH):
    if re.match(r'\d+\.dat', f):
        ns.append(int(f[:-4]))

ns = sorted(ns)
for i in range(len(ns)):
    os.system('..' + os.sep + '..' + os.sep + 'build' + os.sep + 'Release' + os.sep +
              'stap++ ' + '"%s%s%d.dat" > nul' % (PATH, os.sep, ns[i]))
    print('n = %d complete. < %d / %d >' % (ns[i], i + 1, len(ns)))

import calcErr
calcErr.main()
