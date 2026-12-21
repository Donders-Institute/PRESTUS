#!/usr/bin/env bash
# Install the PRESTUS Nexus (macOS, Linux) in one step:
#   bash nexus/install.sh            # from the PRESTUS folder, or from anywhere
#   bash nexus/install.sh --yes      # install Miniforge without asking, if conda is missing
#   bash nexus/install.sh --no-shortcut   # do not add 'PRESTUS Nexus' to the app menu
# On macOS, double-clicking nexus/install.command in Finder does the same.
#
# Uses conda/mamba if it is installed; otherwise offers to install Miniforge
# (conda-forge's conda) into ~/miniforge3. Then creates the environment
# 'prestus-nexus' from environment.yml, or updates it if it exists, and adds a
# 'PRESTUS Nexus' launcher with the PRESTUS icon (macOS: /Applications, or
# ~/Applications without write access there; Linux: the application menu).
# Run it again after a PRESTUS update to update the environment.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
env_name="prestus-nexus"
assume_yes=false
shortcut=true
for arg in "$@"; do
    case "$arg" in
        -y|--yes) assume_yes=true ;;
        --no-shortcut) shortcut=false ;;
        -h|--help) sed -n '2,13p' "$0"; exit 0 ;;
        *) echo "Unknown option: $arg" >&2; exit 2 ;;
    esac
done

find_conda() {
    for c in mamba conda; do
        if command -v "$c" >/dev/null 2>&1; then command -v "$c"; return; fi
    done
    for d in miniforge3 mambaforge miniconda3 anaconda3; do
        if [ -x "$HOME/$d/bin/conda" ]; then echo "$HOME/$d/bin/conda"; return; fi
    done
}

conda_bin="$(find_conda || true)"
if [ -z "$conda_bin" ]; then
    echo "conda was not found. The Nexus needs it once, to install its Python environment."
    if [ "$assume_yes" != true ]; then
        read -r -p "Install Miniforge into $HOME/miniforge3 now? [y/N] " answer
        case "$answer" in [yY]*) ;; *) echo "Stopped. Install conda yourself, then run this again."; exit 1 ;; esac
    fi
    installer="$(mktemp -t miniforge.XXXXXX).sh"
    url="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
    echo "Downloading $url"
    curl -fsSL "$url" -o "$installer"
    bash "$installer" -b -p "$HOME/miniforge3"
    rm -f "$installer"
    conda_bin="$HOME/miniforge3/bin/conda"
fi
echo "Using $conda_bin"

cd "$here"
if "$conda_bin" env list | awk '{print $1}' | grep -qx "$env_name"; then
    echo "Updating the environment '$env_name'..."
    "$conda_bin" env update -n "$env_name" -f environment.yml
else
    echo "Creating the environment '$env_name'..."
    "$conda_bin" env create -n "$env_name" -f environment.yml
fi

# A launcher that starts the Nexus without MATLAB or a terminal. It calls the
# environment's prestus-nexus directly, so it needs no 'conda activate'. Its icon
# is drawn from the PRESTUS logo by prestus_nexus/launcher_icon.py; if that fails,
# the launcher keeps the generic icon.
launcher_id="nl.donders.prestus.nexus.launcher"
is_our_launcher() {   # only ever replace or remove a bundle this installer made
    [ -d "$1" ] && grep -q "$launcher_id" "$1/Contents/Info.plist" 2>/dev/null
}
make_launcher() {
    local exe="$1" py="$2"
    case "$(uname)" in
        Darwin)
            # /Applications (shown in Finder's sidebar) when writable, as for admin
            # users; else ~/Applications. A launcher left in the other one is removed.
            local apps="/Applications" other="$HOME/Applications"
            if [ ! -w "$apps" ]; then apps="$HOME/Applications"; other="/Applications"; fi
            local app="$apps/PRESTUS Nexus.app"
            if is_our_launcher "$other/PRESTUS Nexus.app"; then rm -rf "$other/PRESTUS Nexus.app"; fi
            if [ -e "$app" ] && ! is_our_launcher "$app"; then
                echo "  ($app exists and was not made by this installer: left as it is)"
                return 1
            fi
            rm -rf "$app"
            mkdir -p "$app/Contents/MacOS" "$app/Contents/Resources"
            cat > "$app/Contents/Info.plist" <<'PLIST'
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleName</key><string>PRESTUS Nexus</string>
    <key>CFBundleIdentifier</key><string>nl.donders.prestus.nexus.launcher</string>
    <key>CFBundleExecutable</key><string>prestus-nexus</string>
    <key>CFBundlePackageType</key><string>APPL</string>
    <key>CFBundleIconFile</key><string>AppIcon</string>
    <key>NSHighResolutionCapable</key><true/>
</dict>
</plist>
PLIST
            printf '#!/bin/bash\nexec %q "$@"\n' "$exe" > "$app/Contents/MacOS/prestus-nexus"
            chmod +x "$app/Contents/MacOS/prestus-nexus"
            "$py" -m prestus_nexus.launcher_icon "$app/Contents/Resources/AppIcon.icns" \
                || echo "  (no PRESTUS icon for the launcher; it shows the generic one)"
            # tell Finder and Spotlight about the new bundle and its icon
            local lsr="/System/Library/Frameworks/CoreServices.framework/Frameworks/LaunchServices.framework/Support/lsregister"
            [ -x "$lsr" ] && "$lsr" -f "$app" 2>/dev/null || true
            echo "  or open 'PRESTUS Nexus' in $apps (also found by Spotlight)"
            ;;
        Linux)
            local data="${XDG_DATA_HOME:-$HOME/.local/share}"
            local icon="$data/prestus_nexus/prestus-nexus.png"
            mkdir -p "$data/applications"
            local has_icon=false
            if "$py" -m prestus_nexus.launcher_icon "$icon"; then has_icon=true; fi
            {
                printf '[Desktop Entry]\nType=Application\nName=PRESTUS Nexus\n'
                printf 'Comment=Build and run PRESTUS simulation configs\n'
                printf 'Exec="%s" %%F\n' "$exe"
                if [ "$has_icon" = true ]; then printf 'Icon=%s\n' "$icon"; fi
                printf 'Terminal=false\nCategories=Science;\n'
            } > "$data/applications/prestus-nexus.desktop"
            echo "  or choose 'PRESTUS Nexus' in your application menu"
            ;;
    esac
}

env_dir="$("$conda_bin" env list | awk -v n="$env_name" '$1 == n {print $NF}')"
python="$env_dir/bin/python"
if "$python" -c "import yaml, PyQt6.QtWidgets, prestus_nexus" 2>/dev/null; then
    echo
    echo "PRESTUS Nexus installed."
    echo "  Start it in MATLAB:   prestus_nexus"
    echo "  or in a terminal:     $env_dir/bin/prestus-nexus"
    if [ "$shortcut" = true ]; then
        make_launcher "$env_dir/bin/prestus-nexus" "$python" \
            || echo "  (could not add the 'PRESTUS Nexus' launcher; the lines above still work)"
    fi
else
    echo "The environment was created, but $python cannot import the Nexus." >&2
    echo "See 'Installation' in doc/doc_nexus.md." >&2
    exit 1
fi
