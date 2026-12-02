#!/bin/sh
#
# Install the lawless task into the user's private ccp4i area ($HOME/.CCP4).
# Nothing is written into the CCP4 installation itself.
#
#   gui/ccp4i/install.sh [--lawless PATH] [--pointless PATH] [--uninstall]
#
# --lawless    lawless executable (default: build/lawless in this source tree)
# --pointless  POINTLESS used when "Run POINTLESS first" is ticked; must be
#              newer than 1.13.6, which drops the LAMBDA column
#              (default: pointless on PATH)
#
set -eu

here=$(cd "$(dirname "$0")" && pwd)
srctop=$(cd "$here/../.." && pwd)

lawless="$srctop/build/lawless"
pointless="pointless"
uninstall=0

while [ $# -gt 0 ]; do
  case "$1" in
    --lawless)   lawless=$2; shift 2 ;;
    --pointless) pointless=$2; shift 2 ;;
    --uninstall) uninstall=1; shift ;;
    -h|--help)   sed -n '2,13p' "$0"; exit 0 ;;
    *) echo "install.sh: unknown argument $1" >&2; exit 1 ;;
  esac
done

dot="$HOME/.CCP4"
top="$dot/CCP4I_TOP"
helpdir="$dot/CCP4I_HELP/programs"
moddef="$dot/unix/modules.def"

if [ $uninstall -eq 1 ]; then
  rm -f "$top/tasks/lawless.tcl" "$top/tasks/lawless.def" \
        "$top/templates/lawless.com" "$top/scripts/lawless.script" \
        "$helpdir/lawless.html"
  if [ -f "$moddef" ] && grep -q '#CCP4I USER lawless' "$moddef"; then
    rm -f "$moddef"
    echo "Removed $moddef"
  elif [ -f "$moddef" ]; then
    echo "Left $moddef alone (not written by this script): remove the lawless entries by hand."
  fi
  echo "lawless ccp4i task removed from $top"
  exit 0
fi

# Absolute path, so ccp4i can find the program whatever its PATH
case "$lawless" in
  /*) ;;
  *)  lawless="$(cd "$(dirname "$lawless")" && pwd)/$(basename "$lawless")" ;;
esac
if [ ! -x "$lawless" ]; then
  echo "install.sh: $lawless is not an executable; build lawless first or give --lawless" >&2
  exit 1
fi
case "$pointless" in
  */*) [ -x "$pointless" ] || { echo "install.sh: $pointless is not an executable" >&2; exit 1; } ;;
esac

mkdir -p "$top/tasks" "$top/templates" "$top/scripts" "$helpdir" "$dot/unix"

sed -e "s|@LAWLESS_EXE@|$lawless|" -e "s|@POINTLESS_EXE@|$pointless|" \
    "$here/tasks/lawless.def" > "$top/tasks/lawless.def"
cp "$here/tasks/lawless.tcl"         "$top/tasks/lawless.tcl"
cp "$here/templates/lawless.com"     "$top/templates/lawless.com"
cp "$here/scripts/lawless.script"    "$top/scripts/lawless.script"
cp "$srctop/lawless.html"            "$helpdir/lawless.html"

# Menu entry.  Never overwrite a modules.def this script did not write.
if [ ! -f "$moddef" ] || grep -q '#CCP4I USER lawless' "$moddef"; then
  cp "$here/modules.def.in" "$moddef"
  echo "Menu entry written to $moddef"
else
  echo "NOTE: $moddef already exists and was not written by this script."
  echo "      Merge the entries from $here/modules.def.in into it by hand"
  echo "      (renumber MODULE_*/TASK_* and update N_MODULES/N_TASKS)."
fi

echo "lawless ccp4i task installed in $top"
echo "  lawless:   $lawless"
echo "  pointless: $pointless"
echo "Restart ccp4i: the task is under Data Reduction and Analysis and in the Program List."
