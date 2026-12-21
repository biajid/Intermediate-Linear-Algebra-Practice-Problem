#!/bin/bash

set -euo pipefail

# Commit message
MESSAGE="${1:-Updated linear algebra practice problems}"

# Make sure we are inside the repository
cd "$(dirname "$0")"

# Check the current branch
if [ "$(git branch --show-current)" != "main" ]; then
    echo "Error: You are not on the main branch."
    exit 1
fi

# Prevent accidental removal of the README
if git cat-file -e HEAD:README.md 2>/dev/null &&
   [ ! -f README.md ]; then
    echo "README.md is missing. Restore it before updating."
    exit 1
fi

echo "========================================"
echo "Updating Linear Algebra Book"
echo "========================================"

# Stage all changes
echo "Staging changes..."
git add -A

# Commit only if there are changes
if git diff --cached --quiet; then
    echo "No new changes to commit."
else
    echo "Committing changes..."
    git commit -m "$MESSAGE"
fi

# Attempt the initial push
echo "Uploading to GitHub..."

if git push origin main; then
    echo "Repository successfully updated!"
    exit 0
fi

# If the push fails, synchronize with GitHub
echo "Initial push failed."
echo "Fetching remote changes..."

git fetch origin

# Check whether GitHub contains commits missing locally
if ! git merge-base --is-ancestor origin/main HEAD; then

    echo "Integrating remote changes..."

    if ! git rebase origin/main; then
        echo "Rebase failed. Restoring the pre-rebase state."
        git rebase --abort || true
        echo "Please resolve the conflict manually."
        exit 1
    fi

else
    echo "No remote commits need to be integrated."
    echo "The push may have failed due to authentication or network issues."
fi

# Retry the push
echo "Retrying upload..."

if git push origin main; then
    echo "========================================"
    echo "Repository successfully updated!"
    echo "========================================"
else
    echo "Upload failed. Your local commits are preserved."
    exit 1
fi