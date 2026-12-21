#!/bin/bash
# Install the PRESTUS Nexus on macOS: double-click this file in Finder.
# It opens Terminal and runs install.sh (same options, e.g. --no-shortcut).
cd "$(dirname "$0")" || exit 1
bash ./install.sh "$@"
status=$?
if [ -t 0 ]; then
    echo
    read -r -p "Press Return to close this window. " _
fi
exit $status
