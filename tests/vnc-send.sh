#!/usr/bin/env bash
# Exercise the actual launcher and Python endpoint without a server or keyboard.
set -euo pipefail
cd "$(dirname -- "$0")/.."
fixture=$(mktemp -d)
trap 'rm -rf -- "$fixture"' EXIT
export PATH="$fixture:$PATH"
export VNC_TEST_DIR="$fixture"
cat > "$fixture/ssh" <<'SH'
#!/usr/bin/env bash
set -eu
[[ "$6" == testbox ]] || exit 90
[[ "$7" != *sentinel* ]] || exit 91
export PYTHONPATH="$(cygpath -m "$VNC_TEST_DIR" 2>/dev/null || printf '%s' "$VNC_TEST_DIR")"
exec bash -c "$7"
SH
chmod +x "$fixture/ssh"
mkdir "$fixture/Xlib"
printf 'from . import xtest\n' > "$fixture/Xlib/ext.py"
: > "$fixture/Xlib/xtest.py"
cat > "$fixture/Xlib/__init__.py" <<'PY'
import os
from types import SimpleNamespace as NS
from unittest.mock import MagicMock

X = NS(CurrentTime=0, NONE=0, CopyFromParent=0, SelectionRequest=1,
       SelectionClear=2, KeyPress=3, KeyRelease=4, ControlMask=4, ShiftMask=1,
       Mod1Mask=8, Mod4Mask=64)
Xatom = NS(ATOM=4)
XK = NS(string_to_keysym=str)
protocol = NS(event=NS(SelectionNotify=NS))
error = NS(DisplayError=RuntimeError, XError=RuntimeError)
from . import xtest
xtest.fake_input = lambda d, event, code: print("KEY", code) if event == X.KeyPress else None
d = MagicMock()
display = NS(Display=lambda: d)
d.query_extension.return_value.present = True
d.keysym_to_keycode.side_effect = str
d.intern_atom.side_effect = str
d.screen().root.query_pointer.return_value.mask = 0
d.get_selection_owner.return_value = d.screen().root.create_window.return_value
focus = d.get_input_focus().focus
focus.id = 0x101
focus.get_wm_class.return_value = ("test", os.getenv("VNC_CLASS", "URxvt"))
d.res_query_clients().clients = [NS(resource_base=0x100, resource_mask=0xff)]
dest = MagicMock()
dest.id = 0x102
def receive(prop, target, size, data):
    print("DATA", data.hex())
    if os.getenv("LOSE_FOCUS"):
        d.get_input_focus.return_value.focus = None
dest.change_property.side_effect = receive
ev = NS(type=X.SelectionRequest, requestor=dest, selection="CLIPBOARD",
        target="UTF8_STRING", property=1, time=42)
d.next_event.side_effect = [ev, NS(type=X.SelectionClear)]
if os.getenv("CLIPBOARD_MANAGER"):
    dest.id = 0x202
print("DISPLAY", os.environ["DISPLAY"])
PY

reject() {
  if "$@" > "$fixture/out" 2>&1; then echo "unexpected success: $*" >&2; exit 1; fi
  ! grep -q '^KEY Return' "$fixture/out" || exit 1
}

input=$'sentinel $HOME $(false)\r\nline\t2\n'
hex=$(printf '%s' 'sentinel $HOME $(false) line 2' | od -An -tx1 | tr -d ' \n')
result=$(printf '%s' "$input" | ./vnc-send --window 0x101 testbox)
grep -qx 'DISPLAY :1' <<< "$result"
grep -qx "DATA $hex" <<< "$result"
[[ $(grep '^KEY ' <<< "$result") == $'KEY Control_L\nKEY Alt_L\nKEY v' ]]
result=$(printf '%s' "$input" | VNC_CLASS=Browser ./vnc-send --submit testbox:2)
grep -qx 'DISPLAY :2' <<< "$result"
[[ $(grep '^KEY ' <<< "$result") == $'KEY Control_L\nKEY v\nKEY Return' ]]
grep -q 'class=' < <(./vnc-send --status testbox)
LOSE_FOCUS=1 reject ./vnc-send --submit testbox <<< "$input"
grep -q 'focus or clipboard changed' "$fixture/out"
CLIPBOARD_MANAGER=1 reject ./vnc-send --submit testbox <<< "$input"
grep -q 'clipboard replaced' "$fixture/out"
if grep -q '^DATA ' "$fixture/out"; then exit 1; fi
reject ./vnc-send --window 0x102 testbox <<< "$input"
grep -q 'focused window changed' "$fixture/out"
reject ./vnc-send --submit --copy testbox
reject ./vnc-send --window 0x0 testbox
reject ./vnc-send 'testbox:1;true'
reject ./vnc-send testbox:0
reject ./vnc-send testbox <<< $'danger\033'
reject ./vnc-send testbox <<< $'\xff'
reject ./vnc-send testbox </dev/null
printf '%s\n' 'PASS: vnc-send routing, literal text, shortcuts, submit opt-in and focus guards'
