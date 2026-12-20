# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Generate the isolated block controller from the frozen Kerr variation."""

import shutil
import sys
from pathlib import Path

old, out = map(Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=False)
for f in ["BlockError.hpp", "BlockController.inc"]:
    shutil.copyfile(Path(__file__).parent / f, out / f)
s = (old / "IntegrateRay.cpp").read_text()
p = (old / "Pair.inc").read_text()
p = p[p.index("struct Variational") :]
p = p[: p.index("  std::vector<double> buf")] + """
  std::vector<double> buf{r.accept.counts[0]+r.reject.counts[0],
    r.accept.counts[0],double(r.retries),r.start,double(r.longest),
    double(r.clips),r.last,double(r.calls),0.,t};
""" + p[p.index("  buf.insert") :]
p = p[: p.index("  std::ofstream file")] + """
  for(auto* q:{&r.accept,&r.reject}){
    buf.insert(buf.end(),q->counts.begin(),q->counts.end());
    buf.insert(buf.end(),q->winners.begin(),q->winners.end());
    for(const auto& h:q->hist)buf.insert(buf.end(),h.begin(),h.end());
  }
  buf.insert(buf.end(),r.history.begin(),r.history.end());
  records.at(index_in_batch)=std::move(buf);
}
""" + p[p.index('extern "C"') :]
(out / "Rates.inc").write_text(p)
s = s.replace(
    '#include "KerrJet.hpp"',
    '#include "KerrJet.hpp"\n#include "BlockError.hpp"',
)
s = s.replace('#include "Pair.inc"', '#include "Rates.inc"')
s = s.replace(
    "template <typename BackgroundSpacetime>",
    '#include "BlockController.inc"\n'
    + "template <typename BackgroundSpacetime>",
    1,
)
s = s.replace("epsilon *= 0.5;", "++result.retries; epsilon *= 0.5;")
s = s.replace(
    "const BeamVars state =", "++result.calls; const BeamVars state ="
)
s = s.replace(
    "const State current_state =",
    "++result.clips; const State current_state =",
)
s = s.replace(
    "stepper.do_step(std::cref(rhs));",
    """stepper.do_step(std::cref(rhs));
    if constexpr (std::tuple_size_v<State> == 21) {
      if (!(direction*(stepper.current_time()-step_start_time)>0))
        throw std::runtime_error("No progress");
    }""",
)
s = s.replace(
    "result=Stats{};\n result.keep=mode[1]=='P';",
    """
 result=beam_error::Audit{};
 result.trace=mode[1]=='L'||mode[1]=='T';
 result.legacy=mode[1]=='L';
 result.silent=mode[1]=='S';
 if(resolved.a[0]!=beam_options.abs_tol ||
    resolved.r[0]!=beam_options.rel_tol)
   throw std::runtime_error("Initial tolerance mismatch");""",
)
s = s[: s.index(" if(result.keep)")] + s[s.index(" if(mode[0]=='N')") :]
(out / "IntegrateRay.cpp").write_text(s)
