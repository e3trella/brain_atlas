#!/usr/bin/env bash
# PreToolUse hook for Bash: allow only ./remote.sh run|bg|status|wait.
# Single-quoted text runs on the cluster and is not checked; everything outside it
# must contain no local chaining, pipes, redirects, or command substitution.

command -v jq >/dev/null || { echo "BLOCKED: jq is not installed locally; the only-remote hook cannot check commands." >&2; exit 2; }

cmd=$(jq -r '.tool_input.command // empty')
outside=$(printf '%s' "$cmd" | sed "s/'[^']*'//g")

if [[ "$outside" =~ ^[[:space:]]*\./remote\.sh[[:space:]]+(run|bg|status|wait)[[:space:]] ]] \
   && ! [[ "$outside" =~ [\;\&\|\<\>\`$'\n'] || "$outside" == *'$('* ]]; then
  exit 0
fi

cat >&2 <<'EOF'
BLOCKED: local execution is forbidden (the repository is an sshfs mount).
Use one of:
  ./remote.sh run '<command>'
  ./remote.sh bg -T <task_dir> <name> '<command>'
  ./remote.sh status -T <task_dir> <name>
  ./remote.sh wait -T <task_dir> <name>
Put the remote command in single quotes, and keep pipes, redirects and && inside them.
EOF
exit 2
