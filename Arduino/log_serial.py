#!/usr/bin/env python3
"""
Interactive 115200-baud serial terminal & CSV telemetry logger for the MP5 Arduino PID controller.

Cross-platform replacement for Arduino/log_serial.ps1 (works on Ubuntu/Linux, macOS, and Windows).

Requires pyserial:
    Ubuntu/Debian: sudo apt install python3-serial   (or: pip install pyserial)
    Windows/macOS: pip install pyserial

On Ubuntu/Linux, ensure your user has serial port permissions:
    sudo usermod -aG dialout $USER   (then log out and back in)

Local commands (not sent directly as raw Arduino commands):
    test <deg> [sec] [label] [ff=<V>] : Run an automated step test at <deg> (default 15 s):
                               optionally sets stiction feedforward (`ff <V>`), starts CSV logging (`t 1`),
                               captures 0.5 s baseline, sends `r <deg>`, logs for [sec] seconds, then stops
                               motor (`s`), disables telemetry (`t 0`), closes the CSV, and prints a summary.
                               Type `s` to abort early.
    log on [label]           : Start manual CSV logging (`t 1`) to a new timestamped file
    log off                  : Stop manual CSV logging (`t 0`) and close the CSV file
    count                    : Show logging status and rows saved in the current file
    quit / exit              : Stop logging, close serial port, and exit (Ctrl+C also exits cleanly)

Examples:
    python3 Arduino/log_serial.py
    python3 Arduino/log_serial.py --port /dev/ttyACM0 --ff 0.8 --echo-data
    python3 Arduino/log_serial.py --list-ports
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import sys
import time
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Optional, TextIO

try:
    import serial
    from serial.tools import list_ports
except ImportError:
    print(
        "Error: 'pyserial' is required.\n"
        "Install it with:\n"
        "  Ubuntu/Debian: sudo apt install python3-serial\n"
        "  pip:           pip install pyserial",
        file=sys.stderr,
    )
    sys.exit(1)

IS_WINDOWS = os.name == "nt"
if IS_WINDOWS:
    import msvcrt
else:
    import select
    import termios
    import tty


# ANSI colors (enabled automatically on POSIX; enabled on Windows 10+ VT terminals)
class Color:
    RESET = "\033[0m"
    RED = "\033[31m"
    GREEN = "\033[32m"
    YELLOW = "\033[33m"
    CYAN = "\033[36m"
    GRAY = "\033[90m"
    DEFAULT = ""


def _enable_windows_ansi() -> None:
    if not IS_WINDOWS:
        return
    try:
        import ctypes

        kernel32 = ctypes.windll.kernel32
        handle = kernel32.GetStdHandle(-11)  # STD_OUTPUT_HANDLE
        mode = ctypes.c_ulong()
        if kernel32.GetConsoleMode(handle, ctypes.byref(mode)):
            kernel32.SetConsoleMode(handle, mode.value | 0x0004)  # ENABLE_VIRTUAL_TERMINAL_PROCESSING
    except Exception:
        pass


def cprint(text: str, color: str = Color.DEFAULT) -> None:
    if color:
        sys.stdout.write(f"{color}{text}{Color.RESET}\n")
    else:
        sys.stdout.write(f"{text}\n")
    sys.stdout.flush()


def write_async_line(text: str, color: str = Color.DEFAULT, current_input: str = "") -> None:
    width = max(40, shutil.get_terminal_size((80, 24)).columns - 1)
    blank = " " * min(width, len(current_input) + 4)
    sys.stdout.write(f"\r{blank}\r")
    if color:
        sys.stdout.write(f"{color}{text}{Color.RESET}\n")
    else:
        sys.stdout.write(f"{text}\n")
    sys.stdout.write(f"> {current_input}")
    sys.stdout.flush()


def fmt_num(val: float, max_decimals: int = 3) -> str:
    s = f"{val:.{max_decimals}f}".rstrip("0").rstrip(".")
    return "0" if s in ("", "-0") else s


def format_angle_label(angle_deg: float) -> str:
    s = fmt_num(angle_deg, 2).replace("-", "m").replace(".", "p")
    return f"step_{s}deg"


@dataclass
class CsvLogger:
    path: Path
    writer: TextIO
    rows: int = 0
    t0_ms: Optional[int] = None

    @classmethod
    def create(cls, out_dir: Path, run_label: str) -> "CsvLogger":
        safe_label = re.sub(r"[^A-Za-z0-9_\-]", "_", run_label).strip("_")
        if not safe_label:
            safe_label = "pid_test"
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        path = out_dir / f"{safe_label}_{stamp}.csv"
        writer = open(path, "w", encoding="ascii", newline="\n")
        writer.write("t_ms,ref_deg,theta_deg,x_mm,u_V,mode,lim\n")
        writer.flush()
        return cls(path=path, writer=writer)

    def write_data_line(self, payload: str) -> list[str]:
        parts = payload.split(",")
        if parts:
            try:
                t_val = int(parts[0])
                if self.t0_ms is None:
                    self.t0_ms = t_val
                parts[0] = str(t_val - self.t0_ms)
                payload = ",".join(parts)
            except ValueError:
                pass
        self.writer.write(payload + "\n")
        self.rows += 1
        if (self.rows % 50) == 0:
            self.writer.flush()
        return parts

    def close(self) -> None:
        try:
            self.writer.flush()
            self.writer.close()
        except Exception:
            pass


@dataclass
class ActiveTest:
    angle: float
    duration_sec: float
    start_time: float
    pre_step_sec: float = 0.5
    step_sent: bool = False
    step_time: Optional[float] = None
    peak_theta: Optional[float] = None
    last_theta: Optional[float] = None
    last_x: Optional[float] = None


class NonBlockingConsole:
    """Cross-platform non-blocking character reader with terminal restoration."""

    def __init__(self) -> None:
        self._fd: Optional[int] = None
        self._old_attrs = None

    def __enter__(self) -> "NonBlockingConsole":
        if not IS_WINDOWS and sys.stdin.isatty():
            self._fd = sys.stdin.fileno()
            self._old_attrs = termios.tcgetattr(self._fd)
            tty.setcbreak(self._fd)
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        if not IS_WINDOWS and self._fd is not None and self._old_attrs is not None:
            try:
                termios.tcsetattr(self._fd, termios.TCSADRAIN, self._old_attrs)
            except Exception:
                pass

    def read_char(self) -> Optional[str]:
        if IS_WINDOWS:
            if not msvcrt.kbhit():
                return None
            ch = msvcrt.getwch()
            # Discard extended key prefix (arrows, function keys)
            if ch in ("\x00", "\xe0"):
                if msvcrt.kbhit():
                    msvcrt.getwch()
                return None
            return ch
        else:
            if self._fd is None:
                return None
            ready, _, _ = select.select([self._fd], [], [], 0)
            if not ready:
                return None
            data = os.read(self._fd, 1)
            if not data:
                return None
            ch = data.decode("utf-8", errors="ignore")
            # Consume ANSI escape sequences (arrows, etc.) so they don't pollute inputBuf
            if ch == "\x1b":
                while True:
                    r, _, _ = select.select([self._fd], [], [], 0.005)
                    if not r:
                        break
                    os.read(self._fd, 1)
                return None
            return ch


def detect_arduino_port() -> Optional[str]:
    ports = list(list_ports.comports())
    if not ports:
        return None
    # Prefer Arduino / Mega / ACM / USB-serial devices
    for p in ports:
        desc = f"{p.description or ''} {p.manufacturer or ''}".lower()
        if any(k in desc for k in ("arduino", "mega", "ch340", "cp210", "ftdi", "usb serial")):
            return p.device
    for p in ports:
        if "ttyACM" in p.device or "ttyUSB" in p.device:
            return p.device
    return ports[0].device


def print_available_ports() -> None:
    ports = list(list_ports.comports())
    if not ports:
        print("No serial ports found.")
        return
    print("Available serial ports:")
    for p in ports:
        print(f"  {p.device:<16} {p.description} [{p.hwid}]")


def send_cmd(sp: serial.Serial, cmd: str) -> None:
    sp.write((cmd + "\n").encode("ascii", errors="ignore"))


def parse_args() -> argparse.Namespace:
    default_out = Path(__file__).resolve().parent.parent / "Pendulum experiments"
    parser = argparse.ArgumentParser(
        description="Interactive 115200-baud serial terminal & CSV telemetry logger for the MP5 Arduino PID controller."
    )
    parser.add_argument("-p", "--port", default=None, help="Serial port (e.g. /dev/ttyACM0 or COM4; auto-detected if omitted)")
    parser.add_argument("-b", "--baud", type=int, default=115200, help="Baud rate (default: 115200)")
    parser.add_argument("-o", "--out-dir", type=Path, default=default_out, help=f"CSV output directory (default: {default_out})")
    parser.add_argument("-l", "--label", default="pid_test", help="Default CSV filename label for 'log on' (default: pid_test)")
    parser.add_argument("--ff", type=float, default=-1.0, help="Optional startup stiction feedforward in V (0..5)")
    parser.add_argument("--echo-data", action="store_true", help="Echo incoming DATA,... telemetry lines to console")
    parser.add_argument("--list-ports", action="store_true", help="List available serial ports and exit")
    return parser.parse_args()


def main() -> int:
    _enable_windows_ansi()
    args = parse_args()

    if args.list_ports:
        print_available_ports()
        return 0

    port = args.port or detect_arduino_port()
    if not port:
        cprint("Error: No serial port found. Connect the Arduino or pass --port <device>.", Color.RED)
        return 1

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    sp: Optional[serial.Serial] = None
    logger: Optional[CsvLogger] = None
    logging_active = False
    active_test: Optional[ActiveTest] = None

    try:
        sp = serial.Serial(
            port=port,
            baudrate=args.baud,
            bytesize=serial.EIGHTBITS,
            parity=serial.PARITY_NONE,
            stopbits=serial.STOPBITS_ONE,
            timeout=0.05,
            write_timeout=0.5,
        )
        sp.dtr = True
        sp.rts = True

        cprint(f"Connected to {port} @ {args.baud} baud (logging OFF by default).", Color.GREEN)
        cprint("Waiting for Arduino boot...", Color.GRAY)

        # Drain boot banner for ~1.6 s, then disable 100 Hz telemetry so idle traffic stays quiet
        rx_buf = ""
        boot_deadline = time.monotonic() + 1.6
        while time.monotonic() < boot_deadline:
            n = sp.in_waiting
            if n > 0:
                rx_buf += sp.read(n).decode("ascii", errors="replace")
                while "\n" in rx_buf:
                    raw_line, rx_buf = rx_buf.split("\n", 1)
                    line = raw_line.rstrip("\r").strip()
                    if not line:
                        continue
                    if not line.startswith("DATA,"):
                        if line.startswith("ERR,"):
                            col = Color.RED
                        elif line.startswith("INFO,"):
                            col = Color.CYAN
                        else:
                            col = Color.YELLOW
                        cprint(line, col)
            time.sleep(0.01)

        send_cmd(sp, "t 0")
        if args.ff >= 0.0:
            if args.ff <= 5.0:
                ff_str = fmt_num(args.ff, 3)
                send_cmd(sp, f"ff {ff_str}")
                cprint(f"Applied startup feedforward: ff {ff_str} V", Color.GREEN)
            else:
                cprint(f"Warning: --ff must be between 0 and 5 V (ignored: {args.ff}).", Color.YELLOW)

        cprint("Local commands: test <deg> [sec] [label] [ff=<V>] | log on [label] | log off | count | quit", Color.GRAY)
        cprint("Arduino cmds  : z, r <deg>, s, clear, status, p <kp> <ki> <kd> [tf], ff <V>, c0, c1 <deg>, save", Color.GRAY)
        print()

        input_buf = ""
        running = True

        with NonBlockingConsole() as console:
            sys.stdout.write("> ")
            sys.stdout.flush()

            while running:
                # 1. Drain incoming serial bytes
                n = sp.in_waiting
                if n > 0:
                    rx_buf += sp.read(n).decode("ascii", errors="replace")
                    while "\n" in rx_buf:
                        raw_line, rx_buf = rx_buf.split("\n", 1)
                        line = raw_line.rstrip("\r")
                        if not line.strip():
                            continue

                        if line.startswith("DATA,"):
                            if logging_active and logger is not None:
                                parts = logger.write_data_line(line[5:])
                                if active_test is not None and active_test.step_sent and len(parts) >= 4:
                                    try:
                                        th = float(parts[2])
                                        active_test.last_theta = th
                                        if active_test.peak_theta is None:
                                            active_test.peak_theta = th
                                        elif active_test.angle >= 0 and th > active_test.peak_theta:
                                            active_test.peak_theta = th
                                        elif active_test.angle < 0 and th < active_test.peak_theta:
                                            active_test.peak_theta = th
                                    except ValueError:
                                        pass
                                    try:
                                        active_test.last_x = float(parts[3])
                                    except ValueError:
                                        pass
                            if args.echo_data:
                                write_async_line(line, Color.GRAY, input_buf)
                        elif line.startswith("ERR,"):
                            write_async_line(line, Color.RED, input_buf)
                            if active_test is not None and "ESTOP" in line.upper():
                                send_cmd(sp, "t 0")
                                saved_path = logger.path if logger else ""
                                saved_rows = logger.rows if logger else 0
                                if logger is not None:
                                    logger.close()
                                logger = None
                                logging_active = False
                                active_test = None
                                write_async_line(
                                    f"[TEST] Stopped due to E-STOP. Saved {saved_rows} rows -> {saved_path}",
                                    Color.RED,
                                    input_buf,
                                )
                        elif line.startswith("INFO,"):
                            write_async_line(line, Color.CYAN, input_buf)
                        else:
                            write_async_line(line, Color.YELLOW, input_buf)

                # 2. Advance automated step test state machine
                if active_test is not None:
                    now = time.monotonic()
                    if not active_test.step_sent:
                        if (now - active_test.start_time) >= active_test.pre_step_sec:
                            angle_str = fmt_num(active_test.angle, 3)
                            send_cmd(sp, f"r {angle_str}")
                            active_test.step_sent = True
                            active_test.step_time = now
                            write_async_line(
                                f"[TEST] Step sent: r {angle_str} (logging {fmt_num(active_test.duration_sec, 1)} s; type 's' to abort)",
                                Color.GREEN,
                                input_buf,
                            )
                    else:
                        assert active_test.step_time is not None
                        if (now - active_test.step_time) >= active_test.duration_sec:
                            send_cmd(sp, "s")
                            send_cmd(sp, "t 0")
                            saved_path = logger.path if logger else ""
                            saved_rows = logger.rows if logger else 0
                            peak_str = f"{active_test.peak_theta:.2f}" if active_test.peak_theta is not None else "n/a"
                            final_str = f"{active_test.last_theta:.2f}" if active_test.last_theta is not None else "n/a"
                            x_str = f"{active_test.last_x:.2f}" if active_test.last_x is not None else "n/a"
                            if logger is not None:
                                logger.close()
                            logger = None
                            logging_active = False
                            active_test = None
                            write_async_line(
                                f"[TEST] Done! {saved_rows} rows | peak={peak_str} deg, final={final_str} deg, x={x_str} mm -> {saved_path}",
                                Color.GREEN,
                                input_buf,
                            )

                # 3. Handle non-blocking keyboard input
                while True:
                    ch = console.read_char()
                    if ch is None:
                        break

                    # Ctrl+C or Ctrl+D -> clean exit
                    if ch in ("\x03", "\x04"):
                        sys.stdout.write("\n")
                        sys.stdout.flush()
                        running = False
                        break

                    if ch in ("\r", "\n"):
                        sys.stdout.write("\n")
                        sys.stdout.flush()
                        cmd = input_buf.strip()
                        input_buf = ""
                        cmd_lower = cmd.lower()

                        if cmd_lower in ("quit", "exit"):
                            running = False
                            break
                        elif cmd_lower == "count":
                            if logging_active and logger is not None:
                                cprint(f"[LOCAL] Logging ON: {logger.rows} DATA rows -> {logger.path}", Color.GREEN)
                            else:
                                cprint("[LOCAL] Logging OFF.", Color.GRAY)
                        elif cmd_lower == "log off":
                            send_cmd(sp, "t 0")
                            if logger is not None:
                                saved_path, saved_rows = logger.path, logger.rows
                                logger.close()
                                logger = None
                                logging_active = False
                                cprint(f"[LOCAL] Logging OFF. Saved {saved_rows} rows -> {saved_path}", Color.GREEN)
                            else:
                                logging_active = False
                                cprint("[LOCAL] Logging is already OFF.", Color.GRAY)
                            active_test = None
                        elif cmd_lower == "log on" or cmd_lower.startswith("log on "):
                            if active_test is not None:
                                cprint("[LOCAL] A test is already running. Type 's' to abort it first.", Color.YELLOW)
                            else:
                                run_label = cmd[7:].strip() if len(cmd) > 7 else args.label
                                if logger is not None:
                                    logger.close()
                                logger = CsvLogger.create(out_dir, run_label)
                                logging_active = True
                                send_cmd(sp, "t 1")
                                cprint(f"[LOCAL] Logging ON -> {logger.path}", Color.GREEN)
                        elif cmd_lower == "test" or cmd_lower.startswith("test "):
                            tokens = cmd.split()
                            pos_args: list[str] = []
                            ff_opt: Optional[float] = None
                            ff_err = False

                            for tok in tokens[1:]:
                                if tok.lower().startswith("ff="):
                                    ff_raw = tok[3:]
                                    try:
                                        ff_val = float(ff_raw)
                                        if 0.0 <= ff_val <= 5.0:
                                            ff_opt = ff_val
                                        else:
                                            raise ValueError
                                    except ValueError:
                                        cprint(f"[LOCAL] Invalid ff value '{ff_raw}' (must be 0..5 V).", Color.RED)
                                        ff_err = True
                                else:
                                    pos_args.append(tok)

                            if ff_err:
                                pass
                            elif len(pos_args) < 1:
                                cprint("[LOCAL] Usage: test <angle_deg> [duration_sec=15] [label] [ff=<0..5V>]", Color.YELLOW)
                            else:
                                try:
                                    angle_val = float(pos_args[0])
                                    ok_angle = abs(angle_val) <= 170.0
                                except ValueError:
                                    angle_val = 0.0
                                    ok_angle = False

                                dur_val = 15.0
                                ok_dur = True
                                if len(pos_args) >= 2:
                                    try:
                                        dur_val = float(pos_args[1])
                                        ok_dur = 0.0 < dur_val <= 600.0
                                    except ValueError:
                                        ok_dur = False

                                if not ok_angle:
                                    cprint(f"[LOCAL] Invalid angle '{pos_args[0]}' (must be between -170 and 170 deg).", Color.RED)
                                elif not ok_dur:
                                    cprint(f"[LOCAL] Invalid duration '{pos_args[1]}' (must be > 0 and <= 600 s).", Color.RED)
                                else:
                                    test_label = pos_args[2] if len(pos_args) >= 3 else format_angle_label(angle_val)
                                    if ff_opt is not None:
                                        ff_tag = fmt_num(ff_opt, 2).replace(".", "p")
                                        if len(pos_args) < 3:
                                            test_label = f"{test_label}_ff{ff_tag}V"
                                        send_cmd(sp, f"ff {fmt_num(ff_opt, 3)}")
                                    if logger is not None:
                                        logger.close()
                                    logger = CsvLogger.create(out_dir, test_label)
                                    logging_active = True
                                    active_test = ActiveTest(
                                        angle=angle_val,
                                        duration_sec=dur_val,
                                        start_time=time.monotonic(),
                                    )
                                    send_cmd(sp, "t 1")
                                    ff_note = f", ff={fmt_num(ff_opt, 3)} V" if ff_opt is not None else ""
                                    cprint(
                                        f"[TEST] Starting {fmt_num(angle_val, 3)} deg step test "
                                        f"({fmt_num(dur_val, 1)} s + 0.5 s baseline{ff_note}) -> {logger.path}",
                                        Color.GREEN,
                                    )
                        elif cmd_lower in ("s", "stop") and active_test is not None:
                            send_cmd(sp, "s")
                            send_cmd(sp, "t 0")
                            saved_path = logger.path if logger else ""
                            saved_rows = logger.rows if logger else 0
                            if logger is not None:
                                logger.close()
                            logger = None
                            logging_active = False
                            active_test = None
                            cprint(f"[TEST] Aborted by user. Saved {saved_rows} rows -> {saved_path}", Color.YELLOW)
                        elif cmd:
                            send_cmd(sp, cmd)

                        if running:
                            sys.stdout.write("> ")
                            sys.stdout.flush()
                    elif ch in ("\x08", "\x7f"):
                        if input_buf:
                            input_buf = input_buf[:-1]
                            sys.stdout.write("\b \b")
                            sys.stdout.flush()
                    elif ch.isprintable():
                        input_buf += ch
                        sys.stdout.write(ch)
                        sys.stdout.flush()

                time.sleep(0.005)
    except KeyboardInterrupt:
        print()
    except serial.SerialException as exc:
        cprint(f"Serial error: {exc}", Color.RED)
        return 1
    finally:
        if sp is not None and sp.is_open:
            try:
                if active_test is not None:
                    send_cmd(sp, "s")
                send_cmd(sp, "t 0")
            except Exception:
                pass

        if logger is not None:
            saved_path, saved_rows = logger.path, logger.rows
            logger.close()
            cprint(f"Saved {saved_rows} DATA rows to: {saved_path}", Color.GREEN)

        if sp is not None:
            try:
                if sp.is_open:
                    sp.close()
            except Exception:
                pass

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
