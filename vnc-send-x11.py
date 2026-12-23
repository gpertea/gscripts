"""X11 endpoint for vnc-send. Executed on the selected host over SSH."""
import re
import select
import subprocess
import sys
import time

from Xlib import X, XK, Xatom, display, error, protocol
from Xlib.ext import xtest

LIMIT = 128 * 1024  # One XChangeProperty on a normal Xtigervnc display.


def fail(message):
    raise SystemExit("vnc-send: " + message)


def read_text(stream, mode):
    raw = stream.read(LIMIT + 1)
    if len(raw) > LIMIT:
        fail("input exceeds 128 KiB")
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        fail("expected UTF-8")
    if not text.strip() or re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f-\x9f]", text):
        fail("empty input or control characters")
    if mode != "copy":
        text = re.sub(r"[\t\r\n\u2028\u2029]+", " ", text).strip()
    return text.encode("utf-8")


def focused(d, expected):
    focus = d.get_input_focus().focus
    root = d.screen().root
    if not getattr(focus, "id", None) or focus == root:
        fail("no focused application")
    if expected and expected != focus.id:
        fail("focused window changed")
    w = focus
    while w != root:
        wm_class = w.get_wm_class()
        if wm_class and wm_class[1]:
            return focus, wm_class[1]
        w = w.query_tree().parent
    fail("cannot identify the focused application")


def shortcut(name):
    name = name.lower()
    if name in ("urxvt", "rxvt"):
        return "Control_L+Alt_L+v"
    if name in ("xterm", "uxterm"):
        return "Control_L+Shift_L+Insert"
    if re.search(r"terminal|terminator|tilix|konsole|alacritty|kitty|wezterm|ghostty|sakura", name):
        return "Control_L+Shift_L+v"
    return "Control_L+v"


def send_keys(d, focus, owner, clip, chord):
    codes = [d.keysym_to_keycode(XK.string_to_keysym(key)) for key in chord.split("+")]
    if not all(codes):
        fail("shortcut unavailable on this keyboard")
    # Make the final focus/ownership check and the key sequence atomic with
    # respect to other clients. Never wait for the application under the grab.
    d.grab_server()
    try:
        if d.get_input_focus().focus != focus or d.get_selection_owner(clip) != owner:
            fail("focus or clipboard changed; stopped")
        if d.screen().root.query_pointer().mask & (X.ControlMask | X.ShiftMask | X.Mod1Mask | X.Mod4Mask):
            fail("release keyboard modifiers first")
        for code in codes:
            xtest.fake_input(d, X.KeyPress, code)
        for code in reversed(codes):
            xtest.fake_input(d, X.KeyRelease, code)
    finally:
        d.ungrab_server()
        d.sync()


def deliver(d, focus, chord, data, submit):
    # A clipboard manager reading the selection is not proof of paste.
    # Accept requests only from the X client owning the focused window.
    client = next((c for c in d.res_query_clients().clients
                   if focus.id & ~c.resource_mask == c.resource_base), None)
    if not client or not client.resource_base:
        fail("cannot identify the focused X client")
    clip, targets, utf8, plain, mime = map(d.intern_atom, (
        "CLIPBOARD", "TARGETS", "UTF8_STRING", "text/plain;charset=utf-8", "text/plain"))
    owner = d.screen().root.create_window(0, 0, 1, 1, 0, X.CopyFromParent)
    owner.set_selection_owner(clip, X.CurrentTime)
    send_keys(d, focus, owner, clip, chord)
    deadline = time.monotonic() + 3
    while time.monotonic() < deadline:
        if not d.pending_events() and not select.select([d], [], [], max(0, deadline - time.monotonic()))[0]:
            break
        ev = d.next_event()
        if ev.type == X.SelectionClear:
            fail("clipboard replaced during paste")
        if ev.type != X.SelectionRequest:
            continue
        prop = ev.property or ev.target
        dest = ev.requestor
        sent = False
        if (dest.id & ~client.resource_mask) != client.resource_base or ev.selection != clip:
            prop = X.NONE
        elif ev.target == targets:
            dest.change_property(prop, Xatom.ATOM, 32, [targets, utf8, plain, mime])
        elif ev.target in (utf8, plain, mime) and d.get_input_focus().focus == focus:
            dest.change_property(prop, ev.target, 8, data)
            sent = True
        else:
            prop = X.NONE
        dest.send_event(protocol.event.SelectionNotify(
            time=ev.time, requestor=dest, selection=ev.selection, target=ev.target, property=prop))
        d.sync()
        if sent:
            if submit:
                time.sleep(0.15)
                send_keys(d, focus, owner, clip, "Return")
            return
    fail("no text request from focused client; no Return sent. Check target before retrying")


def main():
    mode, expected = sys.argv[1:]
    if mode != "status":
        data = read_text(sys.stdin.buffer, mode)
    d = display.Display()
    if not d.query_extension("TIGERVNC").present:
        fail("expected an Xtigervnc display")
    if mode == "copy":
        subprocess.run(["xclip", "-selection", "clipboard", "-in", "-target", "UTF8_STRING"],
                       input=data, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                       timeout=5, check=True)
        print("copied to CLIPBOARD")
        return
    focus, name = focused(d, int(expected, 0))
    chord = shortcut(name)
    label = f"window={focus.id:#x} class={ascii(name)} shortcut={chord}"
    if mode == "status":
        print(label)
        return
    if not d.has_extension("XTEST") or not d.has_extension("X-Resource"):
        fail("paste requires XTEST and X-Resource")
    deliver(d, focus, chord, data, mode == "submit")
    print(label, "text delivered", "Return sent" if mode == "submit" else "no Return")


if __name__ == "__main__":
    try:
        main()
    except (OSError, error.DisplayError, error.XError, subprocess.SubprocessError) as exc:
        fail(str(exc))
