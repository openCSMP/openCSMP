#!/usr/bin/env python3
# SPDX-FileCopyrightText: © 2026 The openCSMP project
#
# SPDX-License-Identifier: LGPL-3.0-only
"""
Doxygen input filter of openCSMP (doc/Doxyfile: INPUT_FILTER).

Doxygen passes every input file to this script and reads the documentation from its output. The script organises the
API documentation without changes to the sources:

- Library: every file in source/includes/<dir> and source/modules/<dir> joins the group of its directory, so that the
  tree "Library" follows the directory structure. The groups and their descriptions are in doc/doxygen/library.dox; a
  directory without a group there joins the group of its parent directory.
- Examples: every example joins the group of its menu heading in examples/source/ExamplesMain.cpp (CSMP for
  beginners, C++ examples, ...). The groups are generated from that file, and the text of examples/README.md becomes
  the introduction of "Examples" (doc/doxygen/examples.dox).
- Tests: unit tests join the group of their section in tests/unit_CTests_main.cpp; integration tests, verification
  and validation cases and the CVFEM benchmarks join the groups of "Tests > Integration" (doc/doxygen/tests.dox).
- The hand-written groups of the sources (global functions, enumerations, ...) are kept, but closed off from the
  directory group, so that they appear once, under "Library > Global definitions".
- README.md: its headings get the ids readme_<heading> (so that they do not clash with section labels in the code), a
  table of contents is added, and links to files of the repository become links into this documentation or to GitHub.
- doc/doxygen/*.dox are written in Markdown; the script turns them into documentation comments.

The line numbers of the sources are preserved (the group commands are added on the first and the last line), so that
Doxygen's warnings still point to the right lines.
"""

import os
import re
import sys

ROOT = os.path.dirname( os.path.dirname( os.path.dirname( os.path.abspath( __file__ ) ) ) )
GITHUB = "https://github.com/openCSMP/openCSMP/blob/main/"


def read( path ):
    with open( path, encoding="utf-8", errors="replace" ) as f:
        return f.read()


def slug( text ):
    return re.sub( r"[^a-z0-9]+", "_", text.lower() ).strip( "_" )


# ---- groups defined in doc/doxygen/library.dox ----------------------------------------------------------------------

def library_groups():
    return set( re.findall( r"^@defgroup\s+(\S+)", read( os.path.join( ROOT, "doc/doxygen/library.dox" ) ), re.M ) )


def library_group( parts ):
    """the group of a library directory (path parts below source/includes or source/modules), else of its parent"""
    groups = library_groups()
    parts = [ { "analytical_integration": "analytical", "numerical_integration": "numerical" }.get( p, p ) for p in parts ]
    while parts:
        g = "lib_" + slug( "_".join( parts ) )
        if g in groups:
            return g
        parts = parts[:-1]
    return "openCSMP_library"


# ---- examples: menu headings of examples/source/ExamplesMain.cpp -----------------------------------------------------

def nice_title( heading ):
    t = heading.strip().lower()
    t = t[0].upper() + t[1:]
    for word in ( "CSMP", "CVFEM" ):
        t = re.sub( r"\b" + word + r"\b", word, t, flags=re.I )
    return t


def example_menu():
    """[(group id, title, [example class names])] in the order of the menu"""
    text = read( os.path.join( ROOT, "examples/source/ExamplesMain.cpp" ) )
    text = re.sub( r"/\*.*?\*/", lambda m: "\n" * m.group( 0 ).count( "\n" ), text, flags=re.S )   # drop /* */ blocks
    menu, current = [], None
    for line in text.splitlines():
        h = re.match( r"\s*//\s*([A-Z][A-Z0-9 +/&-]{3,})\s*$", line )
        if h:
            title = nice_title( h.group( 1 ) )
            current = ( "ex_" + slug( title ), title, [] )
            menu.append( current )
            continue
        r = re.search( r"^\s*examplesSuite\.RegisterExample\(\s*new\s+([A-Za-z0-9_]+)", line )
        if r and current:
            current[2].append( r.group( 1 ) )
    return [ m for m in menu if m[2] ]


def example_descriptions():
    """'What you learn' of each menu group, from the table in examples/README.md"""
    d = {}
    for row in re.findall( r"^\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|\s*$", read( os.path.join( ROOT, "examples/README.md" ) ), re.M ):
        d[ row[0].lower() ] = row[1]
    return d


def example_group( path ):
    rel = os.path.relpath( path, os.path.join( ROOT, "examples/source" ) )
    if os.sep in rel:
        return "ex_building_blocks"                          # interrelations/, visitors/
    stem = os.path.splitext( os.path.basename( path ) )[0]
    for gid, title, classes in example_menu():
        if stem in classes:
            return gid
    return "ex_more" if stem.endswith( "_Example" ) else "ex_framework"


def examples_readme():
    """examples/README.md as the introduction of the group "Examples" (without its title; sections with own ids)"""
    text = read( os.path.join( ROOT, "examples/README.md" ) )
    text = re.sub( r"\A#\s[^\n]*\n", "", text )
    text = re.sub( r"^##\s+(.+?)\s*$", lambda m: "# " + m.group( 1 ) + " {#examples_" + slug( m.group( 1 ) ) + "}", text, flags=re.M )
    text = re.sub( r"\(\.\./README\.md#([^)]+)\)", lambda m: "(@ref " + readme_id( m.group( 1 ) ) + ")", text )
    text = text.replace( "`../doc/howto/`", "`doc/howto/` (in the repository)" )
    text = re.sub( r"`source/([A-Za-z0-9_]+)\.(cpp|h)`", lambda m: "`examples/source/" + m.group( 1 ) + "." + m.group( 2 ) + "`", text )
    return text


def generated_example_groups():
    out, descr = [], example_descriptions()
    for gid, title, classes in example_menu():
        out.append( f"@defgroup {gid} {title}\n@ingroup openCSMP_examples\n" )
        what = descr.get( title.lower() ) or descr.get( title.lower().replace( "/", " / " ) )
        if what:
            out.append( what.rstrip( "." ) + ".\n" )
        out.append( f"\nThese examples are under the heading \"{title}\" in the menu of `openCSMP-examples`, in this order:\n" )
        out.append( "".join( f"{i}. @ref csmp::{c} \"{c}\"\n" for i, c in enumerate( classes, 1 ) ) + "\n" )
    out.append( "@defgroup ex_more Further examples\n@ingroup openCSMP_examples\n"
                "Examples that are in `examples/source` but not (or no longer) in the menu of `openCSMP-examples`. "
                "To run one, register it in `examples/source/ExamplesMain.cpp`.\n\n" )
    out.append( "@defgroup ex_building_blocks Building blocks of the examples\n@ingroup openCSMP_examples\n"
                "Interrelations (`examples/source/interrelations`) and visitors (`examples/source/visitors`) written "
                "for the examples; they show how to write your own.\n\n" )
    out.append( "@defgroup ex_framework How the examples are run\n@ingroup openCSMP_examples\n"
                "The base class Example, the menu (`ExampleSuite`) and `ExamplesMain.cpp`, which registers the "
                "examples. Read Example to see what every example inherits, for instance "
                "`CreateWorkingDirectoryAndCopyInputModelFiles()`.\n\n" )
    return "".join( out )


# ---- tests: sections of tests/unit_CTests_main.cpp -------------------------------------------------------------------

def unit_sections():
    """{header basename: (group id, title)} and [(group id, title)] in order"""
    text = read( os.path.join( ROOT, "tests/unit_CTests_main.cpp" ) )
    mapping, order, current = {}, [], None
    for line in text.splitlines():
        if re.match( r"\s*(int|auto)\s+main\s*\(", line ):
            break
        h = re.match( r"\s*//\s*(?:---\s*)?([A-Za-z][^-]*?)\s*(?:---)?\s*$", line )
        if h and ( "---" in line or current ):
            title = h.group( 1 ).strip()
            if title.lower().startswith( ( "spdx", "disable" ) ) or "Licen" in title:
                continue
            if title.lower() == "integration tests":
                current = ( "tests_integration_ctest", "Integration tests run by ctest" )
            else:
                title = title[0].upper() + title[1:]
                current = ( "tests_unit_" + slug( title ), title )
                if current not in order:
                    order.append( current )
            continue
        i = re.match( r'\s*#include\s+"([^"]+)\.h"', line )
        if i and current:
            mapping.setdefault( i.group( 1 ), current )
    return mapping, order


def generated_test_groups():
    out = []
    for gid, title in unit_sections()[1]:
        out.append( f"@defgroup {gid} {title}\n@ingroup tests_unit\n"
                    f"Unit tests of the section \"{title}\" of `tests/unit_CTests_main.cpp`.\n\n" )
    out.append( "@defgroup tests_unit_other Other unit tests\n@ingroup tests_unit\n"
                "Tests in `tests/unit` that are not listed in `tests/unit_CTests_main.cpp`.\n\n" )
    return "".join( out )


def test_group( path ):
    rel = os.path.relpath( path, os.path.join( ROOT, "tests" ) )
    first = rel.split( os.sep )[0]
    if first == "CVFEM":
        return "tests_integration_cvfem"
    if os.sep not in rel:
        return "tests_framework"
    stem = os.path.splitext( os.path.basename( path ) )[0]
    mapping = unit_sections()[0]
    if stem in mapping:
        return mapping[stem][0]
    return "tests_integration_vv" if first == "integration" else "tests_unit_other"


# ---- grouping of a source file ------------------------------------------------------------------------------------------

def group_of( path ):
    rel = os.path.relpath( path, ROOT ).split( os.sep )
    if rel[:2] in ( [ "source", "includes" ], [ "source", "modules" ] ):
        return library_group( rel[2:-1] )
    if rel[:2] == [ "examples", "source" ]:
        return example_group( path )
    if rel[0] == "tests":
        return test_group( path )
    return None


COMMENT = re.compile( r"/\*.*?\*/|//[^\n]*", re.S )
GROUP_CMD = re.compile( r"[@\\](defgroup|addtogroup|weakgroup)\s+(\w+)" )
NAMESPACE_DOC = re.compile( r"[@\\](namespace)\s+([\w:]+)" )
OPEN = re.compile( r"[@\\]\{" )
CLOSE = re.compile( r"[@\\]\}" )
# comments, string and character literals, preprocessor lines (with continuations), braces and semicolons
TOKEN = re.compile( r"//[^\n]*|/\*.*?\*/|\"(?:\\.|[^\"\\\n])*\"|'(?:\\.|[^'\\\n])*'|^[ \t]*#(?:[^\n]*\\\n)*[^\n]*|[{};]",
                    re.S | re.M )
NAMESPACE = re.compile( r"\bnamespace\s+[\w:]+\s*(?:\[\[[^\]]*\]\]\s*)?$" )
TYPE_HEAD = re.compile( r"\b(class|struct|union|enum|namespace)\b" )
# a function defined with a qualified name, e.g. 'void Region<dim>::Accept( ... )' or 'Foo::~Foo()'
MEMBER_DEFINITION = re.compile( r"(?:\w+\s*(?:<[^;{}()]*>)?\s*::\s*)+~?(?:operator\s*[^\s(]+|\w+)\s*\(" )
def without_template_parameters( head ):
    """the head of a declaration without its 'template< ... >' parameter lists, which may contain 'class'"""
    out, i = [], 0
    for m in re.finditer( r"\btemplate\s*<", head ):
        if m.start() < i:
            continue
        depth, j = 1, m.end()
        while j < len( head ) and depth:
            depth += { "<": 1, ">": -1 }.get( head[j], 0 )
            j += 1
        out.append( head[i:m.start()] )
        i = j
    out.append( head[i:] )
    return " ".join( out )


# forward declarations, and using directives (which would put the namespace into the group)
FORWARD_DECLARATION = re.compile( r"^\s*(?:(?:template\s*<[^;{}]*>\s*)?(?:class|struct|union)|using\s+namespace)\s+[\w:]+\s*$" )


def wrap( text, group ):
    """put the classes, functions and enumerations of a file into the group 'group', weakly, so that explicit groups of
    the source take precedence.

    Doxygen does not apply a group opened outside a namespace to the classes and functions inside it, so the group is
    opened at the start of the file and again inside every named namespace. It is kept closed around

    - the namespace statement itself and anonymous namespaces (or the group pages would list the namespace),
    - functions defined with a qualified name, i.e. members defined outside their class (or the group page would list
      them next to their class),
    - forward declarations (or a class would join the group of every file that declares it) and 'using namespace'
      directives (or the group page would list the namespace),
    - the source's own group blocks (or these would become subgroups of the directory).

    Stray closing markers are removed, and groups left open at the end of the file are closed. Nothing is inserted on a
    line of its own, so that the line numbers stay the same."""
    opener, closer = f"/** @weakgroup {group} */ /** @{{ */", "/** @} */"
    inserts = [ ( 0, opener ) ]          # (position, text), applied at the end
    frames = [ { "open": True } ]        # the file and the enclosing named namespaces; the group can be open in the last
    braces = []                          # for every open brace: what to do at its closing brace
    explicit = []                        # open @{ of the source: "group" or "member"
    suspended = []                       # the frame whose group was closed for an explicit group block

    def close( position ):
        f = frames[-1]
        if f["open"]:
            f["open"] = False
            inserts.append( ( position, closer + " " ) )
            return True
        return False

    def reopen( position, frame=None ):
        f = frame or frames[-1]
        if not f["open"] and "group" not in explicit:
            f["open"] = True
            inserts.append( ( position, " " + opener ) )

    statement = 0
    for m in TOKEN.finditer( text ):
        t, start, end = m.group( 0 ), m.start(), m.end()
        if t.startswith( ( "/*", "//" ) ):
            if not t.startswith( ( "/**", "/*!", "///", "//!" ) ):
                continue
            g = GROUP_CMD.search( t ) or NAMESPACE_DOC.search( t )   # a documented namespace would join the group
            if g and g.group( 2 ) == "CSMPUnitTests":      # the old unit-test group: replaced by the test sections
                explicit.extend( [ "drop" ] * len( OPEN.findall( t ) ) )
                inserts.append( ( start, "\0replace\0" + OPEN.sub( " ", t.replace( g.group( 0 ), " " ) ) ) )
            elif g:
                if "group" not in explicit and close( start ):
                    suspended.append( frames[-1] )
                if OPEN.search( t ):
                    explicit.append( "group" )
                elif "group" not in explicit:               # a group definition without members: reopen at once
                    for f in suspended:
                        reopen( end, f )
                    suspended.clear()
            else:
                explicit.extend( [ "member" ] * len( OPEN.findall( t ) ) )       # @name ... @{ member groups
                closes, dropped = len( CLOSE.findall( t ) ), 0
                for _ in range( closes ):
                    if explicit and explicit[-1] == "drop":           # the end of the old unit-test group
                        explicit.pop()
                        dropped += 1
                    elif explicit:
                        if explicit.pop() == "group" and "group" not in explicit:
                            for f in suspended:
                                if any( f is x for x in frames ):
                                    reopen( end, f )
                            suspended.clear()
                    else:                                    # a stray @} would close the directory group
                        dropped += 1
                if dropped:
                    inserts.append( ( start, "\0replace\0" + CLOSE.sub( " ", t, count=dropped ) ) )
            continue
        if t[0] in "\"'":
            continue
        at_namespace_level = not braces or braces[-1][0] == "namespace"
        if t.lstrip().startswith( "#" ):
            statement = min( end + 1, len( text ) )         # after the newline: nothing may be added to a # line
        elif t == ";":
            head = COMMENT.sub( " ", text[statement:start] )
            if at_namespace_level and FORWARD_DECLARATION.match( head ) and close( statement ):
                reopen( end )
            statement = end
        elif t == "{":
            head = COMMENT.sub( " ", text[statement:start] ).rstrip()
            if NAMESPACE.search( head ):
                # closed just before the keyword: a documentation block in front of it (e.g. '@class') stays in the group
                keyword = max( statement, text.rfind( "namespace", statement, start ) )
                parent_closed = close( keyword )
                frame = { "open": False }
                frames.append( frame )
                reopen( end )
                braces.append( ( "namespace", frame, parent_closed ) )
            elif re.search( r"\bnamespace\s*$", head ):     # an anonymous namespace (not documented): keep closed
                braces.append( ( "member", None, close( statement ) ) )
            elif at_namespace_level and MEMBER_DEFINITION.search( head ) \
                 and not TYPE_HEAD.search( without_template_parameters( head ) ):
                braces.append( ( "member", None, close( statement ) ) )
            else:
                braces.append( ( "other", None, False ) )
            statement = end
        elif t == "}":
            kind, frame, reopen_after = braces.pop() if braces else ( "other", None, False )
            if kind == "namespace":
                if frame["open"]:
                    inserts.append( ( start, closer + " " ) )
                frames[:] = [ f for f in frames if f is not frame ]
                suspended[:] = [ f for f in suspended if f is not frame ]
            if reopen_after:
                reopen( end )
            statement = end
    # assemble
    out, pos = [], 0
    for position, piece in sorted( inserts, key=lambda x: x[0] ):
        if piece.startswith( "\0replace\0" ):              # replace the comment that starts here
            comment = TOKEN.match( text, position ).group( 0 )
            out.append( text[pos:position] + piece[len( "\0replace\0" ):] )
            pos = position + len( comment )
        else:
            out.append( text[pos:position] + piece )
            pos = position
    out.append( text[pos:] )
    tail = [ closer ] * len( explicit ) + [ closer for f in frames if f["open"] ]
    return "".join( out ) + "\n" + " ".join( tail ) + "\n"


# ---- markdown -----------------------------------------------------------------------------------------------------------

def github_slug( heading ):
    return re.sub( r"[^\w\- ]", "", heading.strip().lower() ).replace( " ", "-" )


def readme_id( slug_ ):
    return "readme_" + slug_.replace( "-", "_" )


def filter_readme( text ):
    text = re.sub( r"^(#{2,6})\s+(.+?)\s*$", lambda m: m.group( 1 ) + " " + m.group( 2 ) + " {#" + readme_id( github_slug( m.group( 2 ) ) ) + "}",
                   text, flags=re.M )
    text = re.sub( r"\]\(#([^)]+)\)", lambda m: "](#" + readme_id( m.group( 1 ) ) + ")", text )
    text = re.sub( r"\A(#\s[^\n]*\n)", r"\1\n[TOC]\n", text, count=1 )      # the headings are not in the navigation tree
    text = text.replace( "(examples/README.md)", "(@ref openCSMP_examples)" )
    return re.sub( r"\]\((?!https?:|#|@ref)([^)\s]+)\)", lambda m: "](" + GITHUB + m.group( 1 ) + ")", text )


def add_briefs( text ):
    """the first sentence of the description of every group as its brief description, which the lists of groups show"""
    lines, out, i = text.split( "\n" ), [], 0
    while i < len( lines ):
        out.append( lines[i] )
        i += 1
        if not re.match( r"@defgroup\s", out[-1] ):
            continue
        while i < len( lines ) and re.match( r"\s*(@ingroup\b.*)?$", lines[i] ):
            out.append( lines[i] )
            i += 1
        if i >= len( lines ) or re.match( r"\s*[@#|*`>-]|\s*\d+\.", lines[i] ):
            continue
        paragraph = []
        while i < len( lines ) and lines[i].strip() and not lines[i].lstrip().startswith( "@" ):
            paragraph.append( lines[i].strip() )
            i += 1
        sentence = re.match( r"(.*?(?<!\be\.g)(?<!\bi\.e)(?<!\betc)[.!?])(?:\s+(?=[A-Za-z`*(])(.*))?$", " ".join( paragraph ) )
        if sentence:
            out.append( "@brief " + sentence.group( 1 ) )
            if sentence.group( 2 ):
                out += [ "", sentence.group( 2 ) ]
        else:
            out.append( "@brief " + " ".join( paragraph ) )
    return "\n".join( out )


def as_comment( text ):
    """Markdown as a documentation comment: every line gets the decoration ' * ', which Doxygen removes again, so that
    the Markdown (bold text, lists) stays as it is; '*' followed by '/' would end the comment"""
    text = text.replace( "*/", "*\u200b/" )
    return "/**\n" + "".join( " * " + line + "\n" for line in text.split( "\n" ) ) + " */\n"

PAGE_IDS = { "source/includes/integration/pde_operators/PDE_operator_naming_conventions.md": "pde_operator_naming",
             "source/includes/integration/pde_operators/numerical/README_PDE_OPERATORS.md": "pde_operator_catalogue" }


def filter_markdown( path, text ):
    rel = os.path.relpath( path, ROOT )
    text = re.sub( r"\A\s*<!--.*?-->\s*", "", text, flags=re.S )     # the licence comment would hide the page title
    if rel in PAGE_IDS:
        text = re.sub( r"\A(#\s[^\n{]*?)\s*$", lambda m: m.group( 1 ) + " {#" + PAGE_IDS[rel] + "}", text, count=1, flags=re.M )
    if rel == "README.md":
        text = filter_readme( text )
    return text


def filter_dox( path, text ):
    rel = os.path.relpath( path, ROOT )
    if rel == "doc/doxygen/examples.dox":
        text = text.replace( "@examples_readme", examples_readme() ).replace( "@example_groups", generated_example_groups() )
    elif rel == "doc/doxygen/tests.dox":
        text = text.replace( "@unit_test_groups", generated_test_groups() )
    return as_comment( add_briefs( text ) )


def main():
    path = os.path.abspath( sys.argv[1] )
    text = read( path )
    if path.endswith( ".md" ):
        text = filter_markdown( path, text )
    elif path.endswith( ".dox" ):
        text = filter_dox( path, text )
    else:
        # README.md is the start page; an @mainpage block in the sources (CSMP_definitions.h) would replace it
        text = re.sub( r"/\*\*(\s*[@\\]mainpage\b)", r"/*\1", text )
        group = group_of( path )
        if group:
            text = wrap( text, group )
    sys.stdout.write( text )


if __name__ == "__main__":
    main()
