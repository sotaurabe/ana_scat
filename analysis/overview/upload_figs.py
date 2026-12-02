"""figs/ の PNG を Confluence ページに添付し、media_ids.json（ファイル名 → [fileId, collection]）を書く。

認証は環境変数 CONFLUENCE_EMAIL / CONFLUENCE_API_TOKEN から読む（値は表示しない）。
同名の添付があれば新しい版として上書きされる（PUT .../child/attachment）。

    python upload_figs.py
    python build_confluence_html.py   # media_ids.json を使って <figure> 埋め込み版の本文を作る
"""
import json, os, sys, glob
import requests

BASE = 'https://skart.atlassian.net/wiki'
PAGE_ID = '88539138'   # 「ana_scat.pyの仕組み」 https://skart.atlassian.net/wiki/x/AgBHBQ
HERE = os.path.dirname(os.path.abspath(__file__))

email, token = os.environ.get('CONFLUENCE_EMAIL'), os.environ.get('CONFLUENCE_API_TOKEN')
if not email or not token:
    sys.exit('CONFLUENCE_EMAIL と CONFLUENCE_API_TOKEN を設定してください')

FIGS = ['fig_pipeline_flow', 'fig_2d_frame_trace', 'fig_aperture_profile', 'fig_comp_step1_peaks',
        'fig_comp_step2_windows', 'fig_wavecal_residuals_vs_nist', 'fig_step2_resid_all_frames',
        'fig_ha_error_per_frame', 'fig_telluric_drift', 'fig_barycentric_sign',
        'fig_runtime_per_night', 'fig_disk_usage']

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
