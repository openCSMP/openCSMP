// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "CuriouslyRecurringTemplate_Example.h"

using namespace std;

namespace csmp {

/// CRTP base class: Base<T> knows its derived type T at compile time and dispatches to
/// T::ThisIsTheCatch() via static_cast (no virtual function, no run-time cost).
/// Note: CallChildClass() is not called in Run(), so this template member is never instantiated.
template<typename T>
class Base {
  public:
    void CallChildClass() { static_cast<T&>(*this).ThisIsTheCatch(); }
};


/// sub class (demonstrating compile time polymorphism)
class Sub : public Base<Sub> {
  public:
    void ThisIsTheCatch() {}
};


void CuriouslyRecurringTemplate_Example::Specifications()
{
  SetTitle( "Curiously recurring template pattern" );
  SetDifficulty( 2 );
  SetCategory( "Programming in C++" );
  AddAuthor( "P. Lang" );
  AddDescription( "source in: CuriouslyRecurringTemplate_Example.cpp" );
  AddDescription( "combined with safe-by-design static cast" );
}


/**
     Creates a Sub object (Sub derives from Base<Sub>) and prints its mangled run-time type name,
     followed by "CODE EXAMPLE". The CRTP dispatch Base<Sub>::CallChildClass() is not invoked;
     read the source of Base/Sub above for the pattern itself.
*/
void CuriouslyRecurringTemplate_Example::Run()
 {
    Sub  sub;
    //ostream& cout = *GetStream();
    cout <<"\n"<<"CuriouslyRecurringTemplate_Example::Run: object type is: " << typeid(sub).name() << endl;
    cout << "\nCODE EXAMPLE\n";

 } // Run

} // csmp
