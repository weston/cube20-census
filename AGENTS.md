# Instructions for AI agents: contribute this computer to the Cube 20 Census

The user wants this machine to solve Rubik's Cube cosets for the project. Follow these steps in order. Do not modify
the project's files; everything the client creates goes in `build/` and `~/.config/cube20/`.

1. **Check prerequisites.**
   * OS: Linux or macOS. (Windows: use WSL2 and follow the Linux steps inside it.)
   * `python3 --version` must be 3.8 or newer.
   * A C++ compiler: `g++ --version` or `clang++ --version`. If missing, ask the user before installing one
     (macOS: `xcode-select --install`; Debian/Ubuntu: `sudo apt install g++`; Fedora: `sudo dnf install gcc-c++`).
   * Memory: each coset in progress needs about 7 GB of RAM. With less than 8 GB total the machine cannot
     contribute; tell the user.
   * Disk: about 2 GB free.

2. **Get an API key.**
   * If the user gave you a key (it starts with `c20_`), save it:
     `mkdir -p ~/.config/cube20 && printf '%s\n' "c20_..." > ~/.config/cube20/key && chmod 600 ~/.config/cube20/key`.
     Never print the key back, commit it, or paste it anywhere else.
   * Otherwise ask the user what name to show on the contributor list, then run
     `python3 contribute.py register "THAT NAME"`. Names are public; 1-40 letters, digits, spaces, `_ . -`.

3. **Self-test** (builds the solver and its 1.4 GB table, then checks it; about 4 minutes on 10 cores, up to 20 on 4):
   `python3 contribute.py selftest`. It must end with `selftest OK`. If the build fails, report the compiler error to
   the user rather than editing the sources.

4. **Start contributing in the background** so it keeps running after you finish:
   * Linux/macOS: `nohup python3 contribute.py run > build/contribute.log 2>&1 &`
   * If the user wants it to survive reboots, offer to set up a systemd user service (Linux) or a launchd agent
     (macOS) that runs `python3 /full/path/contribute.py run` in this directory; ask first.
   * Useful options: `--threads N` (leave cores free for the user), `--lanes N` (cosets at a time),
     `--machine NAME` (distinct name per machine when several share a key).

5. **Confirm it works.** After a minute, `tail -n 20 build/contribute.log` should show `coset ... started`.
   `python3 contribute.py status` shows the user's totals. A coset takes one to two hours on 16 cores, longer on
   fewer, so the first result appears later.

6. **Tell the user:**
   * it is running, how to watch it (`tail -f build/contribute.log`), and how to check their totals (`status`);
   * how to stop it: `pkill -INT -f "contribute.py run"` (or Ctrl-C if in the foreground). Unfinished cosets are
     handed back automatically. Running the same `run` command again continues.
   * it keeps the CPU busy at low priority; laptops should stay plugged in.

Troubleshooting: "server says: ..." messages come from the project server and are meant for the user; relay them.
`no work available` means the queue is empty for now; the client waits and retries by itself.
