"""figs/ の PNG を Confluence ページに添付し、media_ids.json（ファイル名 → [fileId, collection]）を書く。

認証は環境変数 CONFLUENCE_EMAIL / CONFLUENCE_API_TOKEN から読む（値は表示しない）。
同名の添付があれば新しい版として上書きされる（PUT .../child/attachment）。

    python upload_figs.py
    python build_page.py              # media_ids.json を使って本文を作る
"""
import json, os, sys, glob
import requests

BASE = 'https://skart.atlassian.net/wiki'
PAGE_ID = '88637487'   # 「波長較正の精度改善」 https://skart.atlassian.net/wiki/x/L4BIBQ
HERE = os.path.dirname(os.path.abspath(__file__))

email, token = os.environ.get('CONFLUENCE_EMAIL'), os.environ.get('CONFLUENCE_API_TOKEN')
if not email or not token:
    sys.exit('CONFLUENCE_EMAIL と CONFLUENCE_API_TOKEN を設定してください')

FIGS = ['fig_summary_ha_offset', 'fig_issue_6402_window', 'fig_offset_old', 'fig_method_model_ha',
        'fig_resid_before_after', 'fig_lamp_ha_before_after']

media = {}
url = f'{BASE}/rest/api/content/{PAGE_ID}/child/attachment'
for name in FIGS:
    path = os.path.join(HERE, 'figs', name + '.png')
    with open(path, 'rb') as f:
        r = requests.put(url, auth=(email, token), headers={'X-Atlassian-Token': 'nocheck'},
                         files={'file': (name + '.png', f, 'image/png')}, data={'minorEdit': 'true'})
    if r.status_code >= 300:
        sys.exit(f'{name}: HTTP {r.status_code} {r.text[:300]}')
    j = r.json()
    res = j['results'][0] if 'results' in j else j
    fid = res['extensions']['fileId']
    media[name + '.png'] = [fid, f'contentId-{PAGE_ID}']
    print('uploaded', name, fid)

json.dump(media, open(os.path.join(HERE, 'media_ids.json'), 'w'), indent=1)
print('wrote media_ids.json', len(media))
