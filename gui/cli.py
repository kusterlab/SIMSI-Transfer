# Entry point of the PyInstaller build of the command line tool that the
# GUI runs (see simsi_transfer.spec): simsi_transfer <arguments>.
import multiprocessing
import sys

if __name__ == "__main__":
    # the job pools start their workers by re-running this executable
    multiprocessing.freeze_support()
    # the GUI reads the output through a pipe: show it as it comes, in UTF-8
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)
    from simsi_transfer.main import main

    main(sys.argv[1:])
