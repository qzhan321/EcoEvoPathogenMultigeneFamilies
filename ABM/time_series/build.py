#!/usr/bin/env python3
"""Build the model with the supplied parameter file."""

import argparse
import glob
import os
import shlex
import shutil
import subprocess
import sys

script_dir = os.path.dirname(os.path.abspath(__file__))


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Copy and compile the model with the supplied parameters.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-p", "-P", "--params-file",
                        default=os.path.join(script_dir, "parameters-example.py"))
    parser.add_argument("-d", "-D", "--dest-dir",
                        default=os.path.join(script_dir, "build"))
    parser.add_argument("-c", "--c-compiler", default="cc")
    parser.add_argument("-C", "--cpp-compiler", default="c++")
    parser.add_argument("-f", "--cflags", default="-O2 -g ")
    parser.add_argument("-F", "--cppflags", default="-O2 -g ")
    return parser.parse_args()


def build_sqlite(c_compiler, cflags):
    sqlite_dir = os.path.join(script_dir, "sqlite3")
    if not os.path.exists(os.path.join(sqlite_dir, "sqlite3.o")):
        command = shlex.split(c_compiler) + shlex.split(cflags)
        command += ["-c", "-o", "sqlite3.o", "sqlite3.c"]
        subprocess.check_call(command, cwd=sqlite_dir)


def copy_sources(destination):
    os.makedirs(destination, exist_ok=True)
    shutil.copytree(os.path.join(script_dir, "src"),
                    os.path.join(destination, "src"))
    git_dir = os.path.join(destination, "git")
    os.makedirs(git_dir, exist_ok=True)
    # Metadata is optional when building from a source archive without Git.
    for name, arguments in (
        ("commit.txt", ["rev-parse", "HEAD"]),
        ("log.txt", ["log"]),
        ("diff.txt", ["diff"]),
    ):
        with open(os.path.join(git_dir, name), "w") as output:
            try:
                subprocess.call(["git"] + arguments, cwd=script_dir, stdout=output)
            except FileNotFoundError:
                output.write("Git executable unavailable.\n")


def generate_sources(destination, parameter_file):
    subprocess.check_call(
        [sys.executable, os.path.join(script_dir, "generate_managers.py"),
         "-d", destination]
    )
    subprocess.check_call(
        [sys.executable, os.path.join(script_dir, "generate_parameters.py"),
         "-d", destination, "-p", os.path.abspath(parameter_file)]
    )


def build(destination, compiler, flags):
    os.makedirs(os.path.join(destination, "bin"))
    sqlite_dir = os.path.join(script_dir, "sqlite3")
    command = shlex.split(compiler) + shlex.split(flags)
    command += ["-std=c++11", "-o", "bin/varRdiv"]
    if sys.platform != "darwin":
        command += ["-ldl"]
    command += ["-lpthread", "-I", sqlite_dir,
                os.path.join(sqlite_dir, "sqlite3.o")]
    for pattern in ("generated/managers/*.cpp", "src/*.cpp", "src/util/*.cpp"):
        command += [os.path.relpath(path, destination)
                    for path in sorted(glob.glob(os.path.join(destination, pattern)))]
    for directory in ("src", "src/datamodel", "src/managers", "src/util",
                      "generated", "generated/managers", "/usr/local/include/"):
        command += ["-I", directory]
    print(" ".join(shlex.quote(part) for part in command), flush=True)
    subprocess.check_call(command, cwd=destination)


def main():
    args = parse_arguments()
    destination = os.path.abspath(args.dest_dir)
    build_sqlite(args.c_compiler, args.cflags)
    copy_sources(destination)
    generate_sources(destination, args.params_file)
    build(destination, args.cpp_compiler, args.cppflags)


if __name__ == "__main__":
    main()
