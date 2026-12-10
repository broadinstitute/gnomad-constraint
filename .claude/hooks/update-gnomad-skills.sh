#!/bin/sh
# SessionStart hook: offer the shared gnomAD skills
# (https://github.com/broadinstitute/gnomad-skills) and, once the user has said
# yes, install them as personal skills and keep them current, so
# /gnomad-pr-review, gnomad-commit, gnomad-pr-description and
# gnomad-clean-git-history are available here.
#
# The hook downloads and runs nothing until the user has agreed. The answer is
# kept in ~/.claude/.gnomad-skills-consent ("yes" or "no"). While there is none,
# the hook asks, at most once a day: it shows the user a message and tells Claude
# to put the question to them. The user answers through Claude, or by running
#
#   sh .claude/hooks/update-gnomad-skills.sh --enable    # yes: install now
#   sh .claude/hooks/update-gnomad-skills.sh --disable   # no: don't ask again
#
# After a yes, the skills live in a checkout of gnomad-skills: the one
# ~/.claude/skills is already linked to, if any, or else $GNOMAD_SKILLS_DIR
# (default ~/.claude/gnomad-skills), cloned on first use. Every session runs the
# checkout's scripts/link-skills.sh, which links each skill into ~/.claude/skills
# and leaves alone any skill directory it did not make. The checkout is pulled
# at most once a day. The hook is silent when offline or already current, and
# prints only when there is something to tell the user. Set
# GNOMAD_SKIP_SKILLS_HOOK=1 to turn it off without answering.

[ -n "$GNOMAD_SKIP_SKILLS_HOOK" ] && exit 0
[ -n "$HOME" ] || exit 0
mkdir -p "$HOME/.claude" 2>/dev/null

repo="https://github.com/broadinstitute/gnomad-skills.git"
names="/gnomad-pr-review, gnomad-commit, gnomad-pr-description, gnomad-clean-git-history"
skills="$HOME/.claude/skills"
link="$skills/gnomad-pr-review"
stamp="$HOME/.claude/.gnomad-skills-last-check"
consent="$HOME/.claude/.gnomad-skills-consent"
asked="$HOME/.claude/.gnomad-skills-last-asked"
reload_skills='"hookSpecificOutput": {"hookEventName": "SessionStart", "reloadSkills": true}'
export GIT_TERMINAL_PROMPT=0

# --enable and --disable are run by the user, or by Claude for the user, and not
# by the hook, so what they print is plain text instead of the hook's JSON.
manual=""
case "$1" in
    "") ;;
    --enable)
        manual=1
        echo yes > "$consent" || exit 1
        ;;
    --disable)
        echo no > "$consent" || exit 1
        echo "The shared gnomAD skills will not be installed. Run this script with --enable to change that."
        exit 0
        ;;
    *)
        echo "usage: $0 [--enable | --disable]" >&2
        exit 2
        ;;
esac

# Plain stdout from a SessionStart hook only reaches Claude, so messages for
# the user go in the JSON systemMessage field.
json_escape() {
    printf '%s' "$*" | tr '\n' ' ' | sed 's/\\/\\\\/g; s/"/\\"/g'
}
notify() {
    if [ -n "$manual" ]; then
        printf '%s\n' "$1"
    else
        printf '{"systemMessage": "%s"%s}\n' "$(json_escape "$1")" "${2:+, $2}"
    fi
}
is_checkout() {
    [ -d "$1/.git" ] && [ -f "$1/scripts/link-skills.sh" ]
}
# The skill links and where they point (link-skills.sh rewrites every link, so
# their timestamps change on each run).
links() {
    for f in "$skills"/*; do
        [ -L "$f" ] && printf '%s %s\n' "$f" "$(readlink "$f")"
    done
}

# link-skills.sh links ~/.claude/skills/<name> to <checkout>/skills/<name>, so
# a link into a checkout points back to it. Any other link is ignored.
src="${GNOMAD_SKILLS_DIR:-$HOME/.claude/gnomad-skills}"
if [ -L "$link" ]; then
    linked=$(dirname "$(dirname "$(readlink "$link")")")
    is_checkout "$linked" && src="$linked"
fi
today=$(date +%Y%m%d)

# Nothing below runs without a yes: it clones or pulls a repository and runs a
# script from it. "no" is final until the user runs --enable. With no answer
# yet, ask once a day, and tell Claude to ask too.
answer=$(cat "$consent" 2>/dev/null)
if [ "$answer" != "yes" ]; then
    [ -z "$answer" ] || exit 0
    [ "$(cat "$asked" 2>/dev/null)" = "$today" ] && exit 0
    echo "$today" > "$asked"
    if is_checkout "$src"; then
        what="Turning them on pulls the gnomad-skills checkout at $src at most once a day and runs its scripts/link-skills.sh at every session start."
    else
        what="Installing them clones $repo into $src, links its skills into ~/.claude/skills, and from then on pulls that checkout at most once a day and runs its scripts/link-skills.sh at every session start."
    fi
    for_user="The shared gnomAD skills ($names) are not turned on here. $what Tell Claude yes or no, or run: sh \"$0\" --enable (or --disable to stop this message)."
    for_claude="The shared gnomAD skills ($names) are not turned on for this user, who has not yet said whether they want them. $what In your first reply, ask the user whether to turn them on. Run 'sh \"$0\" --enable' only if they say yes, and 'sh \"$0\" --disable' if they say no. Run neither without their answer."
    printf '{"systemMessage": "%s", "hookSpecificOutput": {"hookEventName": "SessionStart", "additionalContext": "%s"}}\n' \
        "$(json_escape "$for_user")" "$(json_escape "$for_claude")"
    exit 0
fi

checked=""
[ "$(cat "$stamp" 2>/dev/null)" = "$today" ] || checked=1

if ! is_checkout "$src"; then
    if [ -e "$src" ]; then
        # Never clone onto something that is already there; say so once a day.
        [ -n "$checked" ] || [ -n "$manual" ] || exit 0
        echo "$today" > "$stamp"
        notify "The shared gnomAD skills are not installed: $src exists but is not a gnomad-skills checkout. Move it aside, or set GNOMAD_SKILLS_DIR to another location."
        exit 0
    fi
    # Clone into a temporary directory and move it into place, so a clone cut
    # off by the hook's timeout can't leave a partial checkout behind. Offline:
    # the hook says nothing, and tries again next session.
    rm -rf "$src.partial"
    mkdir -p "$(dirname "$src")" 2>/dev/null
    git clone -q "$repo" "$src.partial" >/dev/null 2>&1 \
        && mv "$src.partial" "$src" || {
            rm -rf "$src.partial"
            [ -n "$manual" ] && echo "Could not clone $repo. It is tried again at the next session start."
            exit 0
        }
    echo "$today" > "$stamp"
    skipped=$(sh "$src/scripts/link-skills.sh" 2>&1 >/dev/null)
    notify "Installed the shared gnomAD skills ($names) from $repo into $src and linked them into ~/.claude/skills.${skipped:+ $skipped}${manual:+ Start a new session to load them.}" "$reload_skills"
    exit 0
fi

# Pull at most once a day, and count the day as checked even if the pull fails
# (offline, or a checkout that can't fast-forward), so it isn't retried every
# session. A pull that brings in commits can change a skill's text without
# changing any link, so it asks for a reload too.
changed=""
if [ -n "$checked" ]; then
    echo "$today" > "$stamp"
    head=$(git -C "$src" rev-parse HEAD 2>/dev/null)
    git -C "$src" pull -q --ff-only >/dev/null 2>&1
    [ "$(git -C "$src" rev-parse HEAD 2>/dev/null)" = "$head" ] || changed=1
fi

# Link on every session start: it is local and fast, picks up added or renamed
# skills, and links a skill as soon as whatever blocked it is moved aside.
before=$(links)
skipped=$(sh "$src/scripts/link-skills.sh" 2>&1 >/dev/null)
[ "$(links)" = "$before" ] || changed=1

if [ -n "$manual" ]; then
    echo "The shared gnomAD skills are on, linked from $src.${skipped:+ $skipped} Start a new session to load any change."
elif [ -n "$skipped" ] && [ -n "$checked" ]; then
    notify "gnomad-skills: $skipped" "${changed:+$reload_skills}"
elif [ -n "$changed" ]; then
    printf '{%s}\n' "$reload_skills"
fi

exit 0
