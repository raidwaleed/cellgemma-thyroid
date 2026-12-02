"""Append an exec-pod chunk (stdout = 'SIZE=<pod bytes>\n<base64 of bytes from local offset>') to a local copy."""
import base64, json, re, sys, os
res, local = sys.argv[1], sys.argv[2]
t = open(res).read()
m = re.search(r"Full text: (\S+?\.txt)", t)
if m: t = open(m.group(1)).read()
j = json.loads(t[t.index('{'):t.rindex('}') + 1])
out = j["stdout"]; assert not j.get("truncated"), "truncated"
head, b64 = out.split("\n", 1)
size = int(head.split("=")[1]); data = base64.b64decode(b64.strip())
os.makedirs(os.path.dirname(local), exist_ok=True)
with open(local, "ab") as f: f.write(data)
print(f"pod_size={size} local_size={os.path.getsize(local)} added={len(data)}")
