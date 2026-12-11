#!/usr/bin/env python3
# SPDX-FileCopyrightText: © 2026 The openCSMP project
#
# SPDX-License-Identifier: LGPL-3.0-only
"""
Post-processing of the HTML documentation of openCSMP (run by 'make doc' after Doxygen).

Doxygen's navigation tree lists all groups under one entry ("Contents"), and the headings of the start page (the
README) at its top level. This script makes the tree a table of contents for readers:

- the start page is one entry, "openCSMP", with the headings of the README below it (with the tree enabled, Doxygen
  shows the tables of contents of pages in the tree, not on the pages);
- the groups Library, Examples and Tests replace "Contents", so that they are headings of their own, in the tree on the
  left and in the menu at the top.

It rewrites navtreedata.js (the tree), navtreeindex*.js (the position of every page in the tree, used to open the tree
at the current page) and menudata.js (the menu at the top).

Usage: hoist_navtree.py <html directory>. Running it twice changes nothing.
"""

import glob
import json
import os
import re
import sys


def js_array( text, name ):
    """the JSON value assigned to 'var name' in a Doxygen JavaScript file, and its span"""
    m = re.search( r"var\s+" + re.escape( name ) + r"\s*=\s*", text )
    if not m:
        return None, None
    start = m.end()
    depth, i, in_string = 0, start, False
    while i < len( text ):
        c = text[i]
        if in_string:
            if c == "\\":
                i += 1
            elif c == '"':
                in_string = False
        elif c == '"':
            in_string = True
        elif c in "[{":
            depth += 1
        elif c in "]}":
            depth -= 1
            if depth == 0:
                return json.loads( text[start:i + 1] ), ( start, i + 1 )
        i += 1
    raise ValueError( "unterminated value of " + name )


def main( html ):
    tree_file = os.path.join( html, "navtreedata.js" )
    tree_text = open( tree_file, encoding="utf-8" ).read()
    navtree, span = js_array( tree_text, "NAVTREE" )
    children = navtree[0][2]
    if not any( c[1] == "topics.html" for c in children ):
        print( "hoist_navtree: nothing to do (already done, or no groups)" )
        return
    topics, _ = js_array( open( os.path.join( html, "topics.js" ), encoding="utf-8" ).read(), "topics" )

    # mapping: old position → ("keep", new position): the entry moved, its descendants keep their relative positions;
    #                         ("stop", new position): the entry is gone, its pages are found at the new position
    start = [ navtree[0][0], "index.html", [] ]                        # the start page as one entry ...
    mapping, top = {}, [ start ]
    for i, node in enumerate( children ):
        if node[1] == "index.html":                                    # (Doxygen's own entry of the start page)
            mapping[ ( i, ) ] = ( "stop", ( 0, ) )
        elif node[1].startswith( "index.html#" ):                      # ... with the headings of the README below it
            mapping[ ( i, ) ] = ( "keep", ( 0, len( start[2] ) ) )
            start[2].append( node )
        elif node[1] == "topics.html":                                 # "Contents" → its groups
            mapping[ ( i, ) ] = ( "stop", ( len( top ), ) )
            for k, group in enumerate( topics ):
                mapping[ ( i, k ) ] = ( "keep", ( len( top ), ) )
                top.append( group )
        else:
            mapping[ ( i, ) ] = ( "keep", ( len( top ), ) )
            top.append( node )
    start[2] = start[2] or None
    navtree[0][2] = top
    tree_text = tree_text[:span[0]] + json.dumps( navtree, ensure_ascii=False, indent=1 ) + tree_text[span[1]:]
    open( tree_file, "w", encoding="utf-8" ).write( tree_text )

    def moved( path ):
        for length in range( len( path ), 0, -1 ):
            entry = mapping.get( tuple( path[:length] ) )
            if entry:
                kind, new = entry
                return list( new ) + ( path[length:] if kind == "keep" else [] )
        return path

    for f in sorted( glob.glob( os.path.join( html, "navtreeindex*.js" ) ) ):
        text = open( f, encoding="utf-8" ).read()
        name = re.search( r"var\s+(NAVTREEINDEX\d+)", text ).group( 1 )
        index, s = js_array( text, name )
        index = { page: moved( path ) for page, path in index.items() }
        text = text[:s[0]] + json.dumps( index, ensure_ascii=False, indent=0 ) + text[s[1]:]
        open( f, "w", encoding="utf-8" ).write( text )

    menu_file = os.path.join( html, "menudata.js" )
    if os.path.exists( menu_file ):
        menu = open( menu_file, encoding="utf-8" ).read()
        entries = ",".join( '{text:%s,url:"%s"}' % ( json.dumps( t[0], ensure_ascii=False ), t[1] ) for t in topics )
        menu = re.sub( r'\{text:"[^"]*",url:"topics\.html"\}', entries, menu, count=1 )
        open( menu_file, "w", encoding="utf-8" ).write( menu )
    print( "hoist_navtree: " + ", ".join( t[0] for t in topics ) + " are now top-level entries of the navigation" )


if __name__ == "__main__":
    main( sys.argv[1] if len( sys.argv ) > 1 else "doxygen_doc/html" )
