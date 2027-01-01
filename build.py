"""Write the notebooks of the directory ``source``, and run them with ``--execute``: python build.py [--execute] [NAME ...]"""
import re
import sys
from pathlib import Path

import nbformat as nbf

HERE = Path(__file__).resolve().parent
KERNEL = {'kernelspec': {'display_name': 'Python 3 (ipykernel)', 'language': 'python', 'name': 'python3'}, 'language_info': {'name': 'python'}}


def build(source, execute):
    """Write one notebook. ``# %%`` starts a cell of code, and ``# %% [markdown]`` one of text."""
    notebook = nbf.v4.new_notebook(metadata=KERNEL)
    for number, block in enumerate(re.split(r'(?m)^# %%', source.read_text())[1:]):
        head, _, text = block.partition('\n')
        if 'markdown' in head:
            cell = nbf.v4.new_markdown_cell(re.sub(r'(?m)^# ?', '', text).strip())
        else:
            cell = nbf.v4.new_code_cell(text.strip())
        cell['id'] = f'cell-{number:02d}'
        notebook.cells.append(cell)
    if execute:
        from nbclient import NotebookClient
        NotebookClient(notebook, timeout=900, kernel_name='python3', resources={'metadata': {'path': str(HERE)}}).execute()
        for cell in notebook.cells:
            cell.metadata.pop('execution', None)
    nbf.write(notebook, HERE / f'{source.stem}.ipynb')
    print(source.stem, 'done')


if __name__ == '__main__':
    names = [a for a in sys.argv[1:] if not a.startswith('--')]
    for path in sorted((HERE / 'source').glob('*.py')):
        if not names or path.stem in names:
            build(path, '--execute' in sys.argv)
