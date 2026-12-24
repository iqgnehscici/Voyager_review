"""Verify the signed text sequence in the full review archive, R157 through R375.

Text signatures and local digests show consistency of the stored versions.
They are neither cryptographic signatures by third parties nor proof of priority.
"""
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

R=Path(__file__).resolve().parents[1]/'review'


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify():
    transcript=(R/'dialogue.md').read_text()
    heads=list(re.finditer('^## R([0-9]+)$',transcript,re.M))
    if [int(s.group(1)) for s in heads]!=list(range(157,376)):
        raise ValueError('unexpected number or ordering of rounds')
    for j,head in enumerate(heads):
        k=int(head.group(1))
        part=transcript[head.end():(heads[j+1].start() if j+1<len(heads) else None)].strip()
        q=R/'baton'/f'Q{k}.txt'
        a=R/f'Neon_R{k}.txt'
        msg=q.read_text().strip()
        reply=a.read_text().strip()
        if not (part.startswith(msg) and part.endswith(reply) and msg.endswith('\n----GPT')
                and reply.endswith('\n----Gemini Neon')):
            raise ValueError('transcript mismatch at '+str(k))
        extra=0
        if k==157:
            retry=(R/'baton'/'Q157_retry.txt').read_text().strip()
            extra=1
            if not (retry in part and retry.endswith('\n----GPT')):
                raise ValueError('missing application retry')
        if part.splitlines().count('----GPT')!=1+extra or part.splitlines().count('----Gemini Neon')!=1:
            raise ValueError('check extra text signatures')
        meta=R/'handoffs'/f'R{k}.json'
        channel='text record'
        if meta.exists():
            d=json.loads(meta.read_text())
            if not (d['turn']==k and d['question_sha']==digest(q) and d['response_sha']==digest(a)):
                raise ValueError('mismatched handoff')
            channel=d['channel']
        elif k>=272:
            raise ValueError('missing handoff')
        yield [k,extra,digest(q),digest(a),channel,digest(meta) if meta.exists() else '']


if __name__=='__main__':
    writer=csv.writer(sys.stdout)
    writer.writerow(['round','second_prompt_after_unsigned_error','question_sha256','reply_sha256','record','receipt_sha256'])
    writer.writerows(verify())
