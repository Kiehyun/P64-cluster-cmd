# =============================================================================
# _local_work.py — process a job folder on a local disk and copy it back to the archive (rsync)
#                  작업 폴더를 로컬 디스크에서 처리하고 끝나면 원자료 저장소로 올린다(rsync)
#   Used by 08_01 (default; give --no-local to work directly in the data root).
#   "NAS" in the comments means the network share that holds the data root.
#   Copied unchanged from the observatory code. 08_01 이 쓴다(--no-local 이면 데이터 루트에서 직접).
# =============================================================================
"""
_local_work.py — 천체사진 작업 폴더를 로컬 디스크에서 처리하고 끝나면 NAS(볼트)로 올린다 (2026-10-04)

NAS(SMB) 연결이 처리 도중 자꾸 끊겨, 중간 파일(작업당 3~11 GB)을 NAS 에 직접 읽고 쓰던 처리가 실패했다.
→ 06_01·06_05·06_06 은 기본으로 이 모듈을 써서
  1 NAS 의 C7-AstroPhoto/<이름>/ 에서 이번 실행에 필요한 입력 폴더만 로컬(~/astro_work/C7-AstroPhoto/<이름>/)로 받고
  2 로컬에서 처리한 뒤
  3 rsync 로 NAS 에 올리고, 크기 대조(--size-only dry-run)가 비면 로컬 사본을 지운다.
  NAS 쪽 파일은 지우지 않는다(같은 이름이면 새 결과로 바뀜 — NAS 에서 직접 처리할 때와 같은 결과).
  처리 도중 죽거나(전원·kill) 올리기에 실패하면 로컬 사본과 `.push_pending` 이 남고, 다음 실행이 먼저 올린다.

미전송분 확인·올리기
  python Code/_local_work.py            # 로컬에 남은 작업 폴더 목록(올릴 파일 수·크기)
  python Code/_local_work.py --push     # .push_pending 인 것을 모두 NAS 로 올림
"""
import argparse
import shutil
import subprocess
import sys
import time
from contextlib import contextmanager
from pathlib import Path

OUT_ROOT_NAME = "C7-AstroPhoto"
LOCAL_ROOT = Path.home() / "astro_work"
FLAG = ".push_pending"
NO_PUSH = (FLAG, "_panels")   # 06_05 가 받아 온 패널 사본(읽기 전용)은 올리지 않는다


def file_log(path):
    """화면과 process_log.txt 에 함께 남기는 기록 함수(06_01 Log 와 같은 형식)."""
    from datetime import datetime

    def log(*msg):
        line = f"[{datetime.now():%H:%M:%S}] " + " ".join(str(m) for m in msg)
        print(line, flush=True)
        try:
            with open(path, "a", encoding="utf-8") as f:
                f.write(line + "\n")
        except OSError:
            pass
    return log


def local_dir(name, local_root=LOCAL_ROOT):
    return Path(local_root).expanduser() / OUT_ROOT_NAME / name


def rsync(src, dst, log=print, extra=(), tries=5):
    Path(dst).mkdir(parents=True, exist_ok=True)
    for k in range(tries):
        r = subprocess.run(["rsync", "-a", "--partial", *extra, f"{src}/", f"{dst}/"], capture_output=True, text=True)
        if r.returncode == 0:
            return r.stdout
        log(f"   rsync 재시도 {k + 1}/{tries - 1} (코드 {r.returncode}): {r.stderr.strip()[-300:]}")
        if k < tries - 1:
            time.sleep(30 * (k + 1))
    raise OSError(f"rsync 실패: {src} → {dst}")


def swap_csv_paths(root, old, new):
    """CSV 의 절대 경로(file·src 열)를 NAS ↔ 로컬 작업 폴더로 바꾼다(06_03 등은 NAS 경로를 읽는다)."""
    old, new = str(old) + "/", str(new) + "/"
    for p in Path(root).rglob("*.csv"):
        s = p.read_text(encoding="utf-8")
        if old in s:
            p.write_text(s.replace(old, new), encoding="utf-8")


def pull(nas, local, dirs, log=print, files=("process_log.txt",), only=()):
    """NAS 작업 폴더에서 dirs(하위 폴더)와 files 만 로컬로 받는다. only(예: ["linear_*.fits"])면 그 이름만."""
    local.mkdir(parents=True, exist_ok=True)
    for f in files:
        if (nas / f).exists():
            shutil.copy2(nas / f, local / f)
    flt = [x for pat in only for x in ("--include", pat)] + ["--exclude", "*"] if only else []
    for d in dirs:
        if (nas / d).exists():
            rsync(nas / d, local / d, log, extra=flt)
    swap_csv_paths(local, nas, local)


def push(nas, local, log=print, keep=False):
    """로컬 작업 폴더를 NAS 로 올리고 크기 대조. 성공하면 로컬 사본 삭제(keep 이면 유지). 실패하면 SystemExit(1)."""
    (local / FLAG).touch()
    swap_csv_paths(local, local, nas)
    excl = [x for n in NO_PUSH for x in ("--exclude", n)]
    try:
        rsync(local, nas, log, extra=excl)
        diff = rsync(local, nas, log, extra=[*excl, "--dry-run", "--size-only", "--out-format=%n"])
    except OSError as e:
        print(f"local: NAS 로 올리지 못함 → 로컬 사본 보존 {local} ({e}). "
              f"다음 실행 또는 `python Code/_local_work.py --push` 가 올림", flush=True)
        raise SystemExit(1)
    left = [x for x in diff.splitlines() if x and not x.endswith("/")]
    if left:
        log(f"local: 올린 뒤 크기 다른 파일 {len(left)}개 → 로컬 사본 보존 {local} (예: {left[:3]})")
        raise SystemExit(1)
    (local / FLAG).unlink()
    n = sum(1 for p in local.rglob("*") if p.is_file() and "_panels" not in p.relative_to(local).parts)
    if not keep:
        shutil.rmtree(local)
    msg = f"local: NAS 로 올림·크기 확인({n}개), 로컬 사본 {'유지 ' + str(local) if keep else '삭제'}"
    file_log(nas / "process_log.txt")(msg)   # 로컬 사본이 없어질 수 있으니 NAS 쪽 기록에 덧붙임


def push_pending(nas, local, log=print):
    """지난번에 못 올린 로컬 사본이 있으면 먼저 올린다(받기 전에 불러야 로컬 결과가 NAS 의 옛 파일로 덮이지 않는다)."""
    if (local / FLAG).exists():
        log(f"local: 지난번에 못 올린 로컬 사본부터 올림 {local}")
        push(nas, local, file_log(local / "process_log.txt"), keep=True)


@contextmanager
def workdir(nas, name, need=(), enabled=True, keep=False, local_root=LOCAL_ROOT, log=print, only=()):
    """with workdir(NAS작업폴더, 이름, 필요한하위폴더) as work: … — enabled=False 면 NAS 폴더를 그대로 준다.

    받은 직후 .push_pending 을 만들어 두므로, 처리 도중 프로세스가 죽어도 다음 실행이 먼저 올린다.
    끝나면(예외가 나도) NAS 로 올린다.
    """
    nas = Path(nas)
    if not enabled:
        nas.mkdir(parents=True, exist_ok=True)
        yield nas
        return
    local = local_dir(name, local_root)
    push_pending(nas, local, log)
    pull(nas, local, need, log, only=only)
    (local / FLAG).touch()
    try:
        yield local
    finally:
        push(nas, local, file_log(local / "process_log.txt"), keep=keep)


def pull_readonly(nas, dst, dirs, log=print, files=("process_log.txt",), only=()):
    """다른 작업 폴더(예: 모자이크 패널)를 읽기 전용으로 받아 온다. 그 작업의 로컬 미전송분이 있으면 그것을 쓴다."""
    own = local_dir(Path(nas).name)
    if (own / FLAG).exists():
        raise SystemExit(f"{Path(nas).name}: 로컬 미전송분이 있음({own}) → 먼저 `python Code/_local_work.py --push`")
    pull(nas, dst, dirs, log, files, only)
    swap_csv_paths(dst, dst, nas)   # 읽기만 하므로 CSV 경로는 NAS 그대로
    return dst


def main(argv=None):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from config import get_basedir
    ap = argparse.ArgumentParser(description="로컬에 남은 천체사진 작업 폴더 확인·NAS 로 올리기")
    ap.add_argument("--push", action="store_true", help=".push_pending 인 작업 폴더를 NAS 로 올림")
    ap.add_argument("--local-root", default=str(LOCAL_ROOT))
    ap.add_argument("--basedir", default=None)
    args = ap.parse_args(argv)
    root = Path(args.local_root).expanduser() / OUT_ROOT_NAME
    nas_root = get_basedir(args.basedir) / OUT_ROOT_NAME
    dirs = sorted(p for p in root.iterdir() if p.is_dir()) if root.exists() else []
    if not dirs:
        print(f"{root}: 남은 작업 폴더 없음")
        return
    for local in dirs:
        pend = (local / FLAG).exists()
        excl = [x for n in NO_PUSH for x in ("--exclude", n)]
        todo = rsync(local, nas_root / local.name, extra=[*excl, "--dry-run", "--out-format=%n"]).splitlines()
        todo = [x for x in todo if x and not x.endswith("/")]
        size = sum((local / x).stat().st_size for x in todo if (local / x).is_file())
        print(f"{local.name}: {'미전송(.push_pending)' if pend else '전송 완료(로컬 유지)'}, "
              f"NAS 와 다른 파일 {len(todo)}개 {size / 1e6:.0f} MB")
        if args.push and pend:
            push(nas_root / local.name, local, keep=False)


if __name__ == "__main__":
    main()
