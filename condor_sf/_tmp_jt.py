import jec_check as J
J.SAMPLES = [s for s in J.SAMPLES if s[0] in ("2023BPix data v14", "2023BPix ttbar v14", "2023BPix ttbar v12")]
import sys; sys.argv = ["x", "--files", "1", "--events", "30000", "--out", "/tmp/claude-25132/-uscms-data-d3-zzhao2/80838850-963a-4cf6-b9a5-40c315f31d73/scratchpad/jt.csv"]
J.main()
