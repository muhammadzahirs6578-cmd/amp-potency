import json
import os
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests

BASE = "https://dbaasp.org"
PAGE_SIZE = 100
OUT_PATH = "data/raw/dbaasp_ecoli.json"

thread_local = threading.local()

def get_session():
    if not hasattr(thread_local, "session"):
        thread_local.session = requests.Session()
    return thread_local.session

def fetch_detail(pid):
    url = f"{BASE}/peptides/{pid}"
    for attempt in range(3):
        try:
            r = get_session().get(url, timeout=30)
            if r.ok:
                return r.json()
        except requests.RequestException:
            pass
        time.sleep(1 * (attempt + 1))
    return None

# 1. Page through /peptides to collect all E. coli peptide IDs
ids = []
total_count = None
offset = 0

print("Step 1: Fetching peptide IDs...")
while True:
    r = requests.get(
        f"{BASE}/peptides",
        params={"targetSpecies.value": "Escherichia coli", "limit": PAGE_SIZE, "offset": offset},
        timeout=30,
    )
    r.raise_for_status()
    payload = r.json()
    if total_count is None:
        total_count = payload["totalCount"]
    rows = payload.get("data", [])
    if not rows:
        break
    ids.extend(row["id"] for row in rows)
    print(f"  Fetched {len(ids)} / {total_count} IDs")
    if len(rows) < PAGE_SIZE:
        break
    offset += PAGE_SIZE

print(f"ID check -> fetched: {len(ids)}, API totalCount: {total_count}")

# 2. Fetch full activity records for each ID
print("Step 2: Downloading full peptide records (takes ~1-2 min)...")
records = []
failed = []

with ThreadPoolExecutor(max_workers=10) as pool:
    futures = {pool.submit(fetch_detail, pid): pid for pid in ids}
    for i, fut in enumerate(as_completed(futures), 1):
        pid = futures[fut]
        data = fut.result()
        if data is not None:
            records.append(data)
        else:
            failed.append(pid)
        if i % 250 == 0 or i == len(ids):
            print(f"  Downloaded {i} / {len(ids)} (failed: {len(failed)})")

# 3. Save raw JSON unmodified
os.makedirs("data/raw", exist_ok=True)
with open(OUT_PATH, "w") as f:
    json.dump(records, f)

# 4. Quick check on species/strains captured and file size
ecoli_strains = set()
for rec in records:
    for act in rec.get("targetActivities") or []:
        sp = act.get("targetSpecies")
        name = sp.get("name") if isinstance(sp, dict) else sp
        if name and "coli" in str(name).lower():
            ecoli_strains.add(str(name))

size_mb = os.path.getsize(OUT_PATH) / (1024 * 1024)
print("\n=== DONE ===")
print(f"Saved: {OUT_PATH} ({size_mb:.1f} MB)")
print(f"Records saved: {len(records)} | API totalCount: {total_count} | Failed: {len(failed)}")
print("Sample E. coli strains found:", sorted(ecoli_strains)[:5])