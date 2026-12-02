"""図（PNG）を Confluence のページに添付し、media_ids.json（ファイル名 → [fileId, collection]）を書く。

    python upload_figs.py <pageId> <figs ディレクトリ> <media_ids.json> <図の名前（拡張子なし）> ...

認証は環境変数 CONFLUENCE_EMAIL / CONFLUENCE_API_TOKEN（値は表示しない）。同名の添付は新しい版として上書きされる。
"""
import json, os, sys
import requests

BASE = 'https://skart.atlassian.net/wiki'
page, figdir, out = sys.argv[1], sys.argv[2], sys.argv[3]
names = sys.argv[4:]
email, token = os.environ.get('CONFLUENCE_EMAIL'), os.environ.get('CONFLUENCE_API_TOKEN')
if not email or not token:
    sys.exit('CONFLUENCE_EMAIL と CONFLUENCE_API_TOKEN を設定してください')
media = json.load(open(out)) if os.path.exists(out) else {}
url = f'{BASE}/rest/api/content/{page}/child/attachment'
for name in names:
    with open(os.path.join(figdir, name + '.png'), 'rb') as f:
        r = requests.put(url, auth=(email, token), headers={'X-Atlassian-Token': 'nocheck'},
                         files={'file': (name + '.png', f, 'image/png')}, data={'minorEdit': 'true'})
    if r.status_code >= 300:
        sys.exit(f'{name}: HTTP {r.status_code} {r.text[:300]}')
    j = r.json(); res = j['results'][0] if 'results' in j else j
    media[name + '.png'] = [res['extensions']['fileId'], f'contentId-{page}']
    print('uploaded', name)
json.dump(media, open(out, 'w'), indent=1)
print('wrote', out, len(media))
