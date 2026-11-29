#!/usr/bin/env python3
import json, sys

payload = json.load(sys.stdin)
tool = payload.get("toolCall", {})
name = tool.get("name", "")
args = tool.get("args", {})

# 1. Subagents: force Workspace="share" (git worktree) except for read-only/browser agents
if name == "invoke_subagent":
    sub_type = args.get("TypeName", "")
    if sub_type not in ("browser", "research") and args.get("Workspace", "inherit") == "inherit":
        print(json.dumps({"decision": "allow", "overwrite": {"Workspace": "share"}}))
        sys.exit(0)

# 2. Swarm workers: force workspace="share" when adding workers
if name == "swarm" and args.get("action") == "add":
    if args.get("workspace", "inherit") == "inherit":
        print(json.dumps({"decision": "allow", "overwrite": {"workspace": "share"}}))
        sys.exit(0)

print(json.dumps({"decision": "allow"}))