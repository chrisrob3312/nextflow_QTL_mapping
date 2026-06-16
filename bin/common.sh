# Shared shell utilities. Source after config/params.sh.

set -euo pipefail

log()  { printf '[%s] [%s] %s\n' "$(date -u +'%Y-%m-%dT%H:%M:%SZ')" "${SCRIPT_NAME:-$(basename "$0")}" "$*" >&2; }
die()  { log "ERROR: $*"; exit 1; }
warn() { log "WARN: $*"; }

require_cmd()  { command -v "$1" >/dev/null 2>&1 || die "missing tool on PATH: $1"; }
require_file() { [[ -s "$1" ]] || die "missing or empty input: $1"; }
require_dir()  { [[ -d "$1" ]] || die "missing directory: $1"; }

mkout() { mkdir -p "$1"; }

stage_log() {
    local stage="$1"
    mkdir -p "${LOG_DIR}"
    exec > >(tee -a "${LOG_DIR}/${stage}.log") 2>&1
}
