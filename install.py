"""
Install the ANUGA sediment transport and vegetation operators into an
existing ANUGA package.

Either copies the operator modules into the ``operators`` directory of the
installed ANUGA package, or (with ``--link``) creates symbolic links so that
edits made in this repository are picked up by ``import anuga``.
"""

import argparse
import os
import shutil
import sys


OPERATOR_FILES = (
    'sed_transport_operator.py',
    'vegetation_operator.py',
)

SOURCE_DIR = os.path.dirname(os.path.realpath(__file__))


def banner(*lines):
    """Print ``lines`` framed by a row of hashes."""

    print('')
    print('#' * 60)
    for line in lines:
        print(line)
    print('#' * 60)
    print('')


def anuga_operators_dir():
    """Return the ``operators`` directory of the installed ANUGA package."""

    try:
        import anuga
    except ImportError:
        banner(
            'CANNOT INSTALL THE OPERATORS!',
            'ANUGA must be installed before running this script.',
            'Find it at https://github.com/GeoscienceAustralia/anuga_core',
        )
        sys.exit(1)

    return os.path.join(anuga.__path__[0], 'operators')


def confirm_overwrite(dst, assume_yes):
    """Ask whether ``dst`` may be replaced. Returns True if it may."""

    if assume_yes:
        return True

    print('\nThe file %s already exists within the anuga package.' % dst)
    return input('Overwrite? (y/n): ').strip().lower() == 'y'


def install_symlinks(operators_dir, assume_yes):
    """Link the operator modules into ``operators_dir``."""

    if os.path.basename(os.path.dirname(SOURCE_DIR)) == 'Downloads':
        banner(
            'WARNING!',
            'The --link flag creates symbolic links from the current position',
            'of the operator scripts to the ANUGA package.',
            "Make sure that you've moved the anugaSed folder to its final",
            "location before running this script (ie. get it out of the",
            'Downloads folder!).',
            'No symlinks were created.',
        )
        return 0

    banner('Creating symbolic links:')

    linked = 0

    for filename in OPERATOR_FILES:

        src = os.path.join(SOURCE_DIR, 'operators', filename)
        dst = os.path.join(operators_dir, filename)

        if os.path.lexists(dst):
            if not confirm_overwrite(dst, assume_yes):
                print('\nNot linking ' + src)
                continue
            os.remove(dst)

        try:
            os.symlink(src, dst)
        except OSError as e:
            print('\nCould not link %s: %s' % (filename, e))
            continue

        print('\n' + src + ' --> ' + dst)
        linked += 1

    return linked


def install_copies(operators_dir, assume_yes):
    """Copy the operator modules into ``operators_dir``."""

    copied = 0

    for filename in OPERATOR_FILES:

        src = os.path.join(SOURCE_DIR, 'operators', filename)
        dst = os.path.join(operators_dir, filename)

        if os.path.lexists(dst) and not confirm_overwrite(dst, assume_yes):
            print('\nNot copying ' + src)
            continue

        shutil.copy2(src, dst)
        copied += 1

    return copied


def main():

    parser = argparse.ArgumentParser(description=__doc__.strip().split('\n')[0])

    parser.add_argument(
        '--link',
        action='store_true',
        help='Create symbolic links within the installed ANUGA package '
             'instead of stand-alone files, to preserve version control.')

    parser.add_argument(
        '-y', '--yes',
        action='store_true',
        help='Overwrite existing operator files without prompting.')

    args = parser.parse_args()

    operators_dir = anuga_operators_dir()

    if args.link:
        installed = install_symlinks(operators_dir, args.yes)
        verb = 'Created %d symlinks.' % installed
    else:
        installed = install_copies(operators_dir, args.yes)
        verb = 'Installed %d files.' % installed

    skipped = len(OPERATOR_FILES) - installed

    banner('Success!' if installed else 'Nothing installed.',
           '%s Skipped %d files.' % (verb, skipped),
           'Target: ' + operators_dir)

    return 0 if installed else 1


if __name__ == '__main__':
    sys.exit(main())
