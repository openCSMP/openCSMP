# How to use this documentation {#finding_your_way}

[TOC]

This documentation is generated from the openCSMP sources. The navigation on the left has these sections:

| Section | What you find there |
|---------|---------------------|
| **openCSMP** (start page) | What openCSMP is, how to install and build it, and how to run the examples and tests |
| **Guides** | This page, the @ref key_concepts "key concepts" of openCSMP, and @ref further_documentation "further documentation" |
| **Library** | All classes and functions of the library, in the order of its source directories (`source/includes` and `source/modules`), with a short description of each directory |
| **Examples** | The example programs, grouped like the menu of `openCSMP-examples`, and how to run them |
| **Tests** | How to run the tests, and the unit and integration tests, which are also code samples |
| **Classes** | An alphabetical index of all classes and their class hierarchy |
| **Files** | All files of the library, the examples and the tests |

The search box at the top right finds classes, functions, variables and pages by name.

# A suggested path for newcomers {#newcomer_path}

1. Install and build openCSMP with the @ref readme_quick_start "Quick Start" on the start page.
2. Read the @ref key_concepts "key concepts" (10 minutes).
3. Run `Interfaces_Example` and then the examples under @ref ex_csmp_for_beginners "CSMP for beginners", in their
   order (see @ref openCSMP_examples). Read the documentation of each example here and its source code in `examples/source`.
4. Look up the classes the examples use in the @ref openCSMP_library "Library" or with the search box.
5. Write your own program in `examples/source/Experimental_Example.cpp`.

# Reading a class page {#reading_a_class_page}

A class page begins with a short description, followed by the list of its members and, further down, the detailed
description, which often explains the purpose and design of the class. Many classes are templates of the spatial
dimension, for instance `Model<dim>`; `dim` is 1, 2 or 3 (written `1U`, `2U` and `3U` in the code). The diagrams show the
classes it is derived from and the classes it uses; click on a class to go there.

The page of a function lists its parameters and return value. Most functions have a one-line description in the header
file, which your IDE also shows while you type.
