#!/bin/sh
set -eu
cd "$(dirname "$0")"

if ! command -v npm >/dev/null 2>&1; then
  echo "Node.js and npm are required. Install Node.js, then run this script." >&2
  exit 1
fi

if [ ! -d node_modules ]; then
  echo "Installing the app dependencies..."
  npm install
fi

npm run dev -- --open
