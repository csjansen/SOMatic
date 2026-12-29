#!/bin/bash
# buildSite.sh now uses all processor threads itself. This stays for scripts
# that call it by its old name.
exec "$(dirname "$0")/buildSite.sh" "$@"
