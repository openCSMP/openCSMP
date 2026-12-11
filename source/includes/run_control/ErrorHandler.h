// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_ERROR_HANDLER_H
#define CSMP_ERROR_HANDLER_H

#include "GenericSingleton.h"
#include "Exception.h"
#include <string>
#include <map>
#include <utility>
#include <vector>

namespace csmp {

/// reporting level set for the error handler; default=verbose
enum CSMP_OUTPUT_LEVEL : std::int8_t { VERBOSE=100, SILENT=0, IMPORTANT_OUTPUT=1, PROCESS_OUTPUT=2, INFO_OUTPUT=3 };

/**
 
@brief The singleton ErrorHandler implements an issue reporting scheme to support 
platform-specific message capabilities like error
windows or specific options that can be specified for core-dumps etc. 
The error handler further documents the progression of issues that occur during
a run so that warnings etc. leading up to an error can be examined in the 
'Runtime.log' file. Thus, the aim is
to provide diagnostics of when and under what conditions an
error arose.  

@author S.K. Matthai
@author Stephen G. Roberts
@date 1999

@section ErrorHandler_h_messages Messages 

The ErrorHandler classifies (by the enumeration CSMP_MESSAGE in Exception.h),
the different messages that are sent to it as INFOs, WARNINGs, ERRORs, and
FATAL_ERRORs: 

@code
enum CSMP_MESSAGE : std::int8_t { INFO=0, EXCEPTION=-1, WARNING=-2, ERROR=-3, FATAL_ERROR=-4 };
@endcode

Every message is printed (unless the reporting level is SILENT) and recorded as

@code
WARNING: Class::Method: message
@endcode

If a FATAL_ERROR or an EXCEPTION is reported, the ErrorHandler writes the
messages so far to 'ErrorHandler.log' and throws a csmp::Exception, which ends
the run unless it is caught. The same happens when the number of ERRORs reaches
MaximumNumberOfErrors().
 
@section ErrorHandler_h_design Design Intent

The ErrorHandler prints messages to 'cout' and records them; at the end of the
program its destructor writes them to the log file 'Runtime.log' in the working
directory. To be able to trace a message to its source, a string
that consists of the class and method name from which the message originated
must be supplied as the second argument of Note(). In case of an overloaded method
additional information may be included in parentheses which identifies the called
method uniquely, for example:

@code
ErrorHandler::Note(CSMP_MESSAGE, string, string, string)
@endcode

Messages which are written to file, are automatically preceded by the time
(with milliseconds) at which the message originated. Since messages
may also contain numerical data in the description of the error message
the ErrorHandler interface is overloaded to accept std::string arguments
(std::string has overloaded operators that allow the method writer to convert 
numbers to strings). The functionality of the ErrorHandler is planned to be 
extended to handle top level (C++) exceptions. For this purpose the standard
exception base classes exception, logic_error, and runtime_error will be
subclassed for CSMP-specific error types.

A goal of the exception handling is to store the transient state
of a run before it gets aborted such that it can be carried on from this
state at a later time, when the error condition has been properly
diagnosed.
 
 
@section ErrorHandler_h_applicability Applicability

The ErrorHandler is used inside high-level CSMP objects like the
Model etc.. Only those which carry enough information so that it makes sense
to collect user-readable diagnostics from a CSMP run are logged. 
Atomic generic classes report errors directly to the
'cerr' stream.
 

@section ErrorHandler_h_structure Structure

ErrorHandler is a base-level class using STL maps to store the
different types of error messages.
 
 
@section ErrorHandler_h_participants Participants

A singleton instance(static) is created upon loading the csmp core library.
 
 
@section ErrorHandler_h_collaborations Collaborations

ErrorHandler uses the functionality of STL maps and the std::string class.
The Standard_IO_Handler is used in dialogs with a console user.
Each message is recorded with the local time at which it occurred.
 
 
@section ErrorHandler_h_consequences Consequences

The consequent usage of the ErrorHandler turns it into an 'Observer'
object the functionality of which may be widely extended in future
implementations. For the time being, the user can use the 'Runtime.log' file
and the screen output to obtain a detailed progress report for his/her
CSMP run. Interaction with the run, however, is still very limited.
 
 
@section ErrorHandler_h_implementation Implementation

The ErrorHandler stores the message strings in 3 maps corresponding
to the message types: INFO, WARNING, ERROR. Since only a single FATAL_ERROR
can occur before the run is terminated, it is lumped into the ERROR
map. A fourth container records all messages in the order of their occurrence,
each with its time; in the log file, all messages are logged in this order. 

The error log file is written by the destructor of the error handler. Because
the destructor of a global object is called last, this assures that all
messages that arise in the destruction process are logged as well. 
 
 
@section ErrorHandler_h_application Application Examples

The ErrorHandler is implemented as a Singleton pattern (GoF).

A reference to the ErrorHandler instance is acquired as such

@code
#include "ErrorHandler.h"
...
ErrorHandler& csmp_error( ErrorHandler::Instance() );
...
csmp_error.Note( ERROR, "MyClass::ProblematicMethod()", "what actually went wrong" );

@endcode

after which one can call the handler

@code
csmp_error.Note( ERROR, "IterativeAlgorithm<dim>::Iterations", "Solution did not converge! " );
@endcode

alternatively, if i.e. just a single call is to be made

@code
ErrorHandler::Instance().Note( ERROR, "IterativeAlgorithm<dim>::Iterations", "Solution did not converge! " );
@endcode

@todo SKM - resolve how ErrorHandler should interact with exception handling

@todo SKM - use typename capability to find out from which inherited object the message came

@todo SKM - allow user to intervene and fix some problems

*/
class ErrorHandler : public GenericSingleton<ErrorHandler> {

  friend class GenericSingleton<ErrorHandler>;

  public:
    /// writes a file called 'Runtime.log' with all the current messages when the program terminates
    ~ErrorHandler();

    /// sets output reporting level to verbose (reporting of all events to cout and cerr)
    void Verbose( bool VERBOSE );
  
    /// reports whether the reporting level is set to VERBOSE
    bool Verbose() const;
  
    /// sets output to corresponding CSMP_OUTPUT_LEVEL
    void ReportingLevel( CSMP_OUTPUT_LEVEL verb );
  
    /// returns the current setting of the CSMP_OUTPUT_LEVEL
    CSMP_OUTPUT_LEVEL ReportingLevel() const;

    /// use as @code ErrorHandler& csmp_error( ErrorHandler::Instance() ); csmp_error.Note( WARNING, "class::method where this comes from", messsage ); @endcode
    void Note( CSMP_MESSAGE err_type,
               const std::string& source,
               const std::string& message );
  
    /// 4 argument version of Note(): the two message strings are joined with a blank
    void Note( CSMP_MESSAGE err_type,
               const std::string& source,
               const std::string& message1,
               const std::string& message2 );

    void PrintInfos() const;
    void PrintWarnings() const;
    void PrintErrors() const;
  
    /// returns how many errors are allowed before program termination is triggered
    size_t MaximumNumberOfErrors() const;
  
    /// writes the messages so far in chronological order to file; called before a run is ended by a FATAL_ERROR, an EXCEPTION or too many errors
    void WriteErrorsToFile( const char* err_file="ErrorHandler.log" );

    /// prints the number of messages of each type and all messages in chronological order to 'cerr'
    void Out() const;

  private:
    /// sets default to VERBOSE, error limit to 10'000, and counters to zero; private because ErrorHandler is a singleton
    ErrorHandler();

  private:

    CSMP_OUTPUT_LEVEL  verbose_;      ///< CSMP_OUTPUT_LEVEL stored as a short enumeration (see csmp::Exception)
    long               errors_;       ///< errors incurred where something actually went wrong as opposed to a problem with- or without consequences
    long               warnings_;     ///< problems incurred
    long               total_;        ///< total issues logged
    const long         error_limit_;  ///< number of errors that are allowed to occur before program terminates

    //       originator & message      
    std::multimap<std::string,std::string>  minfos_;          ///< log of info messages
    std::multimap<std::string,std::string>  mwarnings_;       ///< log of warnings
    std::multimap<std::string,std::string>  merrors_;         ///< log of errors
    //          time         message
    std::vector<std::pair<std::string,std::string> >  error_sequence_;  ///< all messages in the order of their occurrence
 }; 
 
} // csmp
 
 #endif






 
 
