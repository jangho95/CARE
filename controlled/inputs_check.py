from validate import *
for name,mi,seed,arm in schedule(1)['fleet']:
    z=subprocess.check_output([R/'bin/placement','inputs',str(mi),str(seed),arm,'-'])
    assert z==(I/(name+'.txt')).read_bytes()
print('120 ordered fleet inputs reproduced')
