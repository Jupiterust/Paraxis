from control import *
import sys
sys.stdout.reconfigure(encoding='utf8')
m=Meter()
with m.pack('A','计量通过后复读签批原稿'):
    with m.op('read','授权记录名称修正后回读'):
        task=TASKS/(TITLE+'_正式执行任务书_v1.0_待三方签批.md')
        sign=TASKS/(TITLE+'_v1.0_三方签批与负责人执行授权关联.md')
        raw=task.read_bytes(); signed=sign.read_bytes()
        assert len(raw)==18898 and digest(raw)==SHA and SHA.encode() in signed
        print(signed.decode('utf-8-sig'));print(raw.decode('utf-8-sig'))
