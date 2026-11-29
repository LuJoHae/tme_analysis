#!/usr/bin/env python3
import json, os, subprocess, sys, urllib.request

payload = json.load(sys.stdin)
cwd = payload.get("cwd") or (payload.get("workspacePaths") or ["."])[0]
conv_id = payload.get("conversationId", "")


def git(args):
    return subprocess.check_output(
        ["git", "-C", cwd] + args, text=True, stderr=subprocess.DEVNULL
    ).strip()


try:
    branch = git(["symbolic-ref", "--short", "HEAD"])
except Exception:
    try:
        branch = "detached@" + git(["rev-parse", "--short", "HEAD"])
    except Exception:
        print("{}")
        sys.exit(0)

# 1. Prefix conversation title in IDE/App sidebar via local ConversationService
ls_addr = os.environ.get("ANTIGRAVITY_LS_ADDRESS")
csrf = os.environ.get("ANTIGRAVITY_CSRF_TOKEN")
if ls_addr and csrf and conv_id:
    headers = {
        "Content-Type": "application/json",
        "Connect-Protocol-Version": "1",
        "x-antigravity-csrf-token": csrf,
    }
    try:
        req = urllib.request.Request(
            f"http://{ls_addr}/product.v1.ConversationService/GetConversation",
            data=json.dumps({"conversationId": conv_id}).encode(),
            headers=headers,
        )
        conv = json.loads(urllib.request.urlopen(req, timeout=2).read())
        cur_title = conv.get("annotations", {}).get("title") or conv.get(
            "state", {}
        ).get("summary") or "Agent"
        # Strip any old [branch] prefix and apply current branch
        if cur_title.startswith("[") and "] " in cur_title:
            cur_title = cur_title.split("] ", 1)[1]
        upd = urllib.request.Request(
            f"http://{ls_addr}/product.v1.ConversationService/UpdateConversation",
            data=json.dumps({
                "conversationId": conv_id,
                "annotations": {"title": f"[{branch}] {cur_title}"},
            }).encode(),
            headers=headers,
        )
        urllib.request.urlopen(upd, timeout=2).read()
    except Exception:
        pass

# 2. Render a UI-only banner in the chat thread (model sees "", 0 prompt tokens)
print(
    json.dumps({
        "injectSteps": [{
            "systemMessage": {
                "systemMessage": "",
                "metadata": {
                    "user_markdown": f"**Branch:** `{branch}` &nbsp;|&nbsp; **Worktree:** `{cwd}`"
                },
            }
        }]
    })
)