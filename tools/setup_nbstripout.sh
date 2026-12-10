#!/usr/bin/env sh
# Run once after cloning (from the repo root): registers the nbstripout git filter in .git/config.
# .gitattributes (tracked) already routes *.ipynb through this filter.
git config filter.nbstripout.clean    "sh tools/nbstripout_filter.sh"
git config filter.nbstripout.smudge   cat
git config filter.nbstripout.required true
git config diff.ipynb.textconv        "sh tools/nbstripout_filter.sh -t"
echo "nbstripout filter configured:"; git config --get-regexp 'filter.nbstripout|diff.ipynb'
