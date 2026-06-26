import os
BASE = r"F:/nano-everything/mini-theory-of-computation/4. mini-communication-complexity/mini-rectangle-rank-method"

def write_file(relpath, content):
    full = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w", encoding="utf-8") as f:
        f.write(content)
    print(f"Created {relpath}")
