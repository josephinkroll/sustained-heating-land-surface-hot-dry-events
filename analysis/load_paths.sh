# Source this file to export the CDH_* variables of analysis/paths.env into the current shell:
#     source analysis/load_paths.sh
# Variables that are already set in the environment keep their value (same rule as in the R and Python loaders).

_cdh_env="$(dirname "${BASH_SOURCE[0]}")/paths.env"
while IFS='=' read -r _cdh_key _cdh_val; do
  case "$_cdh_key" in ''|\#*) continue ;; esac
  _cdh_val="${_cdh_val%\"}"; _cdh_val="${_cdh_val#\"}"
  if [ -z "${!_cdh_key:-}" ]; then export "$_cdh_key=$_cdh_val"; fi
done < "$_cdh_env"
unset _cdh_env _cdh_key _cdh_val
