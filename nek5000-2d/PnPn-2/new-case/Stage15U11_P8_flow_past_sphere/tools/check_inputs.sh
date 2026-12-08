#!/bin/bash
# Safe to source or execute. Do not lose exported resolved paths before sbatch.
_u9_tool_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
if _u9_exports=$(python3 "$_u9_tool_dir/resolve_inputs.py"); then
  eval "$_u9_exports"
  unset _u9_exports _u9_tool_dir
else
  unset _u9_exports _u9_tool_dir
  return 2 2>/dev/null || exit 2
fi
