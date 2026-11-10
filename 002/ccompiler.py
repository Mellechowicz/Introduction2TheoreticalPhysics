"""
Laboratory Class 002 — C Shared Library Compiler Wrapper
========================================================
Adapted from https://github.com/Mellechowicz/IThPh (003/run/ccompiler.py).

Compiles C source files (.c) into position-independent shared libraries (.so)
using GCC so they can be loaded into Python via `ctypes`.
"""

import os
import subprocess
from pathlib import Path
from typing import List, Optional


class CSharedLibraryCompiler:
    """
    A wrapper class to compile C source files into shared libraries (.so)
    using command-line compilers (default: gcc).
    """

    def __init__(
        self,
        source_file: Optional[str | Path] = None,
        output_dir: Optional[str | Path] = None,
        compiler: str = "gcc",
        flags: Optional[List[str]] = None,
    ) -> None:
        self.source_file = Path(source_file).resolve() if source_file else None
        self.output_dir = Path(output_dir).resolve() if output_dir else None
        self.compiler = compiler

        if flags is None:
            self.flags = ["-O3", "-Wall", "-Wextra", "-pedantic"]
        else:
            self.flags = list(flags)

    def compile(
        self,
        source_override: Optional[str | Path] = None,
        output_name: Optional[str] = None,
    ) -> str:
        """
        Compiles the C file into a shared library (.so) and returns its absolute path.
        """
        target_source = Path(source_override).resolve() if source_override else self.source_file
        if not target_source or not target_source.exists():
            raise FileNotFoundError(f"Source file not found: {target_source}")

        target_dir = self.output_dir if self.output_dir else target_source.parent
        os.makedirs(target_dir, exist_ok=True)

        lib_prefix = "lib"
        lib_ext = ".so"

        if output_name:
            final_name = output_name
            if not final_name.startswith(lib_prefix):
                final_name = lib_prefix + final_name
            if not final_name.endswith(lib_ext):
                final_name = final_name + lib_ext
        else:
            final_name = f"{lib_prefix}{target_source.stem}{lib_ext}"

        output_path = target_dir / final_name

        cmd = [self.compiler, *self.flags]
        if "-shared" not in cmd:
            cmd.append("-shared")
        if "-fPIC" not in cmd:
            cmd.append("-fPIC")

        cmd.extend(["-o", str(output_path), str(target_source), "-lm"])

        print(f"[Compiler] Executing: {' '.join(cmd)}")
        try:
            subprocess.run(
                cmd,
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            print(f"[Compiler] Success! Shared library created at: {output_path}")
            return str(output_path.absolute())
        except subprocess.CalledProcessError as exc:
            print(f"[Compiler] Compilation error:\n{exc.stderr}")
            raise RuntimeError("C shared library compilation failed.") from exc
