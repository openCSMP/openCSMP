// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "PolicyBased_Example.h"

using namespace std;

namespace csmp {


class PolicyOne
  {
  public:
    void doSomething1(){}
  };


class PolicyTwo
  {
  public:
    void doSomething1(){}
    void doSomething2(){}
  };


template<class Policy>
class Base : public Policy {};


class AsYouKnowIt
  {
  public:
    void Interface1(){}
    void Interface2(){}
  };


void PolicyBased_Example::Specifications()
  {
    SetTitle( "Policy-based class design" );
    SetDifficulty( 2 );
    SetCategory( "Programming in C++" );
    AddAuthor( "P. Lang" );
    AddDescription( "source in: PolicyBased_Example.cpp" );
    AddDescription( "brief overview of the concept: Base<Policy> inherits its interface from the policy class" );
    AddDescription( "(PolicyOne: doSomething1; PolicyTwo: doSomething1 and doSomething2)" );
    AddDescription( "meant to be read in the source; at run time it only prints 'CODE EXAMPLE'" );
  }


void PolicyBased_Example::Run()
  {
    AsYouKnowIt asYouKnowIt;
    asYouKnowIt.Interface1();
    // ...

    Base<PolicyOne> singleInterface;
    singleInterface.doSomething1();
    
    // this doesn't work, compiler would nicely spot
    // singleInterface.doSomething2();

    Base<PolicyTwo> doubleInterface;
    doubleInterface.doSomething1();
    doubleInterface.doSomething2();

    //ostream& cout = *GetStream();
    cout << "\nCODE EXAMPLE\n";

  } // Run

} // csmp
