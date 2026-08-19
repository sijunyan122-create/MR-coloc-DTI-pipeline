import json
import sys

nb_path = r"c:\Users\junyan\Desktop\论文提交材料\Alzheimers_Research_Therapy_Draft\初稿手稿+附件+修改意见\所有代码\notebooks\01_preprocessing\embedding_preprocessing.ipynb"

with open(nb_path, 'r', encoding='utf-8') as f:
    nb = json.load(f)

# 1. Remove PPI graph cell (id="4eaf4307-c3e5-4588-81d2-9805bb4774a3")
ppi_cell_id = "4eaf4307-c3e5-4588-81d2-9805bb4774a3"
original_count = len(nb['cells'])
nb['cells'] = [cell for cell in nb['cells'] if cell.get('id') != ppi_cell_id]
removed_count = original_count - len(nb['cells'])
print(f"Removed {removed_count} PPI graph cell(s)")

# 2. Clean up imports in first cell - remove pickle and torch_geometric
first_cell = nb['cells'][0]
new_source = []
for line in first_cell['source']:
    if 'from torch_geometric.data import Data' in line:
        print(f"Removed import: {line.strip()}")
        continue
    if 'import pickle' in line:
        print(f"Removed import: {line.strip()}")
        continue
    new_source.append(line)
first_cell['source'] = new_source

with open(nb_path, 'w', encoding='utf-8') as f:
    json.dump(nb, f, indent=1, ensure_ascii=False)

print(f"\nFinal cell count: {len(nb['cells'])}")
print("Notebook saved successfully.")
