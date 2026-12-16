#! /usr/bin/env bash
# ABOUTME: Sets up the repository's .venv from uv.lock (installing uv first if missing)
# ABOUTME: Usage: scripts/setup_venv.sh [--user | --dev]; --dev adds the dev extra

run_command() {
    if ! "$@"; then
        echo "Unable to run command: $*"
        exit 1
    fi
}

SCRIPT_DIR="$(realpath "$(dirname "$0")")"
SOURCE_DIR="$(dirname "$SCRIPT_DIR")"
VENV_DIR="$SOURCE_DIR/.venv"

if [[ ! -f "$SOURCE_DIR/pyproject.toml" ]]; then
    echo "pyproject.toml not found at: $SOURCE_DIR"
    exit 1
fi

mode="user"
while [[ $# -gt 0 ]]; do
    case "$1" in
    --user)
        mode="user"
        shift
        ;;
    --dev)
        mode="dev"
        shift
        ;;
    *)
        echo "Invalid option: $1"
        exit 1
        ;;
    esac
done

if ! command -v uv >/dev/null; then
    if ! command -v curl >/dev/null; then
        echo "uv is not installed and curl was not found to install it."
        echo "Install curl, or install uv yourself: https://docs.astral.sh/uv/"
        exit 1
    fi

    echo "uv not installed. Installing uv ..."
    if ! curl -LsSf https://astral.sh/uv/install.sh | sh; then
        echo "Unable to install uv. Please install uv to continue"
        exit 1
    fi
    export PATH="$HOME/.local/bin:$PATH"
fi

if ! command -v uv >/dev/null; then
    echo "Unable to detect uv command"
    exit 1
fi

# The exact versions of uv.lock (as CI installs them), JAFF itself editable.
# --locked stops if uv.lock is out of date with pyproject.toml instead of
# rewriting it.
if [[ $mode == "user" ]]; then
    run_command uv sync --locked --project "$SOURCE_DIR"
elif [[ $mode == "dev" ]]; then
    run_command uv sync --locked --extra dev --project "$SOURCE_DIR"
fi

echo
echo "Virtual environment successfully setup at:"
echo "$VENV_DIR"

echo
echo "Activate it with:"
echo "source $VENV_DIR/bin/activate"
