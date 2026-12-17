"""Check that the two root certificates reject one deliberately changed centre.
Only temporary copies are modified. This does not search for other roots.
"""
from pathlib import Path
import tempfile
import json
import subprocess
import sys
import ast

def main():
    source=Path(__file__).resolve().parent
    original=(source/'Saari5_Check.py').read_text(encoding="utf-8")
    assignments={n.targets[0].id:n.value for n in ast.parse(original).body
                 if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name)}
    centre=ast.literal_eval(assignments['CENTER'])
    data=json.loads((source/'box.json').read_text(encoding="utf-8"))
    if centre!=list(map(int,data['center_numerators'])) or ast.literal_eval(assignments["BITS"])!=384:
        raise ValueError("the two unaltered centres differ")
    print("PASS. Both original centres match exactly.")
    changed=centre[0]+2**264  # add 2^-120 to a, leaving the box radius unchanged
    data['center_numerators'][0]=str(changed)
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder)
        if original.count(str(centre[0]))!=1:
            raise ValueError('ambiguous centre replacement')
        (root/'Saari5_Check.py').write_text(original.replace(str(centre[0]),str(changed)),encoding="utf-8")
        (root/'PositionAudit.py').write_bytes((source/'PositionAudit.py').read_bytes())
        (root/'box.json').write_text(json.dumps(data),encoding="utf-8")
        for script,error in [('Saari5_Check.py','failed centre displacement bound'),
                             ('PositionAudit.py','displacement failed')]:
            proc=subprocess.run([sys.executable,'-I','-B',script],cwd=root,capture_output=True,text=True)
            if proc.returncode==0 or not proc.stderr.rstrip().endswith("ArithmeticError: "+error):
                raise ArithmeticError("unexpected rejection behaviour for "+script+"\n"+proc.stderr)
            print("PASS.",script,"rejected the shifted centre at its displacement test.")

if __name__=="__main__":
    main()
