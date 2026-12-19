import json, subprocess
from replay import M,A,check,read,parse_net,query_audit
controls=read(M/'reference.json')
check(len(controls)==112,'control size')
for r in controls:
    f=M/(r['name']+'.net')
    for t,status in ((r['opt'],'sat'),(r['opt']-1,'unsat')):
        q=json.loads(subprocess.check_output([A/'flow','test',f,'0',str(t),'120000'],timeout=155))
        check(query_audit(q,parse_net(f),t,120000,0)==status,r['name'],t)
        if status=='sat':check(q['cost']==r['opt'],'shorter plan',r['name'])
print('112/112 fresh paired decisions, 224 horizons')
