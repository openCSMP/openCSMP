// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include <chrono>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <sstream>
#include "ErrorHandler.h"
#include "Standard_IO_Handler.h"

using namespace std;

namespace csmp {

namespace {

/// the current local time with milliseconds, e.g. '2026-12-10 10:42:16.123', for the chronological record of messages
string timeStamp()
{
    const auto        now  = chrono::system_clock::now();
    const time_t      secs = chrono::system_clock::to_time_t( now );
    const auto        ms   = chrono::duration_cast<chrono::milliseconds>( now.time_since_epoch() ).count() % 1000;
    ostringstream     out;
    out << put_time( localtime( &secs ), "%Y-%m-%d %H:%M:%S" ) <<'.'<< setw(3) << setfill('0') << ms;
    return out.str();
}

/// the origin of a message without trailing colons or blanks, which some callers append
string originOf( const string& source )
{
    const size_t end = source.find_last_not_of( ": " );
    return end == string::npos ? source : source.substr( 0, end + 1 );
}

} // anonymous namespace

/**

Default constructor initializes message counters to zero, sets the maximum
error limit to a gratuitous 100 such that you can stumble quite far into a 
first draft of a simulation, and sets the message reporting mode to verbose.
 
@section ErrorHandler_cpp_application Application

The default constructor is the only constructor for the error handler and 
it is called before the simulation enters main(). 
*/
ErrorHandler::ErrorHandler()
   : verbose_(VERBOSE), errors_(0), warnings_(0), total_(0), error_limit_(10000)
 {
 }
 


/**

The destructor of the ErrorHandler has a special role in that it dumps
all the recorded messages in chronological order into the text file
'Runtime.log' in the working directory, for examination of the conditions
which caused an error or which occurred until the normal termination of the run. 

@section ErrorHandler_cpp_application_2 Application

Destructors are called automatically when a C++ program exits normally.
If a run is ended by a FATAL_ERROR, an EXCEPTION or by too many errors,
WriteErrorsToFile() writes the messages up to that point to 'ErrorHandler.log',
because the destructor is not called if the exception is not caught. 

 */
ErrorHandler::~ErrorHandler()
 {
    ofstream ofs;
    
    // before exiting errors are logged to file
    // ----------------------------------------
    // create output file (overwrite earlier file)
    // log messages
    if ( !error_sequence_.empty() )
      {
         ofs.open( "Runtime.log", ios::out|ios::trunc );
         if ( !ofs )
           {
              cerr << "ErrorHandler (Destructor): Cannot open error documentation file !\n" << endl;
              return;
           }
         ofs << "ErrorHandler (Destructor): logfile: Runtime messages in chronological sequence " << endl;
         ofs <<"(if this starts with an info or a warning, there were no errors):"<< endl;
         for ( const auto& [time, message] : error_sequence_ )
           ofs << time <<"  "<< message << endl;
          
         if ( !merrors_.empty() ) {
             ofs << "\nErrorHandler (Destructor): logfile: CSMP ERROR messages in sequence of occurrence:" << endl;
             for ( multimap<string,string>::const_iterator
                   wit=merrors_.begin(); wit!=merrors_.end(); wit++ )
               ofs << (*wit).first <<": "<< (*wit).second << endl;
           }
         if ( !mwarnings_.empty() ) {
             ofs << "\nErrorHandler (Destructor): logfile: CSMP WARNING messages in sequence of occurrence:" << endl;
             for ( multimap<string,string>::const_iterator
                   wit=mwarnings_.begin(); wit!=mwarnings_.end(); wit++ )
               ofs << (*wit).first <<": "<< (*wit).second << endl;
           }
         if ( !minfos_.empty() ) {
             ofs << "\nErrorHandler (Destructor): logfile: CSMP INFO messages in sequence of occurrence:" << endl;
             for ( multimap<string,string>::const_iterator
                   wit=minfos_.begin(); wit!=minfos_.end(); wit++ )
               ofs << (*wit).first <<": "<< (*wit).second << endl;
           }
           
         ofs.close();
      }
      
 } // end




/**

Writes all the messages which occurred until now, in chronological order,
to a text file, by default 'ErrorHandler.log'. Note() calls it before a run
is ended by a FATAL_ERROR, an EXCEPTION or by too many errors. This is
similar to what the destructor of the error handler does with 'Runtime.log'.

@section ErrorHandler_cpp_messages Messages

WriteErrorsToFile() will report if it cannot open the output file and prompt the
user for a new file name such that the event sequence until the error
occurred can still be recorded. 
*/
void ErrorHandler::WriteErrorsToFile( const char* err_file )
 {
    // before exiting errors are logged to file
    // ----------------------------------------
    // create output file (overwrite earlier file)
    // log messages
    ofstream   ofs;
    char       ofile[50];
    
    if ( !error_sequence_.empty() )
      {
         ofs.open ( err_file, ios::out|ios::trunc );
         if ( !ofs )
           {
              cerr << "ErrorHandler::WriteErrorsToFile: Cannot open error documentation file !" << endl;
              cerr << "\nPlease enter a new valid output file name: ";
              cin >> ofile;
              ofs.open ( ofile, ios::out|ios::trunc );
              return;
           }
         ofs <<"ErrorHandler::WriteErrorsToFile: Logfile created before abnormal program termination."<< endl;
         ofs <<"CSMP messages in chronological sequence:" << endl;
         for ( const auto& [time, message] : error_sequence_ )
           ofs << time <<"  "<< message << endl;
         ofs.close();
      }
    
 } // end WriteErrorsToFile




/**
    Returns the maximum number of errors that the ErrorHandler permits before 
    issueing a fatal (program terminating) error.
*/
size_t ErrorHandler::MaximumNumberOfErrors() const
 { return static_cast<size_t>(error_limit_); }






/**

Method to suppress runtime error messages. The latter can still be
output selectively by listing the message maps using the Print...()
methods.  

*/
void ErrorHandler::Verbose( bool verb )
{
    verbose_ = ( verb ? VERBOSE : SILENT );
}

bool ErrorHandler::Verbose() const
{
    return ( verbose_ == VERBOSE );
}


/**
    Sets the level of error reporting
*/
void ErrorHandler::ReportingLevel( CSMP_OUTPUT_LEVEL verb )
{
    verbose_ = verb;
}


/**
    Returns the current level of error reporting
*/
CSMP_OUTPUT_LEVEL ErrorHandler::ReportingLevel() const
{
    return verbose_;
}


 
/**

Two versions of the Note() method are provided such that CSMP objects
can report their messages to the ErrorHandler. These are distinguished
by the number and type of arguments. 

@section ErrorHandler_cpp_arguments Input Arguments

The first argument is an enumeration named csmp_error with four optional
values INFO, WARNING, ERROR, and FATAL_ERROR. The last value will prompt
the error handler to terminate the CSP run. An INFO just refers to 
information that may be helpful for the user. In the case of a WARNING
something looks as if it may have gone wrong but it may have no 
consequences for the run or it may have been done on purpose. An ERROR
has occurred if something went wrong such that it corrupts part of the 
computation. Finally, in the case of a FATAL_ERROR, the error is so
severe that there is no point to continue the simulation.  

The second argument must give the object class and the name of the method
which was being executed when the message was send. This argument helps to
track down where a problem did arise. 

The third and other arguments are used for information strings and/or to
describe the condition under which a problem did arise. Variable values 
can be added here through using the number-to-string operators of the 
string class before the string is supplied as a method argument. 

@section return Return Arguments

The input arguments are used by Note() to compose the message that is sent
to 'cout' and recorded with the time at which it arose:
@code
WARNING: Class::Method: message
@endcode 

@section ErrorHandler_cpp_implementation Implementation

Note() counts the messages of the different types and stores them in the
respective maps for later output. 

@section ErrorHandler_cpp_application_3 Application

Especially, to direct messages to a target output device and to create a
protocol of a simulation run. 
*/
void ErrorHandler::Note( CSMP_MESSAGE err_type,
                         const string& source, const string& msg )
 {
   // 1. logging the message by type
    switch( err_type )
      {
         case INFO:        minfos_.insert( make_pair(source,msg) );
           break;
         case WARNING:     mwarnings_.insert( make_pair(source,msg) );
                           warnings_++;
           break;
         case ERROR:
         case EXCEPTION:
         case FATAL_ERROR: merrors_.insert( make_pair(source,msg) );
                           errors_++;
           break;
         default: cerr <<"\nErrorHandler::Note: error of unknown type was detected."<< endl;
                  terminate();
      }
   total_++;

   // 2. recording the message in chronological order: type, origin (Class::Method) and text
   const string message = parseMessage( err_type ) + ": " + originOf( source ) + ": " + msg;
   error_sequence_.emplace_back( timeStamp(), message );

   // 3. ending the run: the log is written first, because the destructor is not called if the exception is not caught
   if ( err_type == EXCEPTION ) {
        WriteErrorsToFile();
        throw Exception( err_type, source.c_str(), msg );
     }
   if ( err_type == FATAL_ERROR ) {
        cout <<"\n"<< message << endl;
        cout.flush();
        WriteErrorsToFile();
        throw Exception( err_type, source.c_str(), msg );
     }

   // 4. reporting the message
   if ( verbose_ ) {
        cout <<"\n"<< message << endl;
        cout.flush();
#ifdef CSMP_MANUAL_TESTING 
        if ( err_type != WARNING && err_type != INFO ) {
             cerr <<"\nErrorHandler: ";
             if ( Standard_IO_Handler().YesNo("\tDo you want to continue") == false )
               throw std::exception();
          }
#endif
     }
   // terminating the run if too many errors occured
   if ( errors_ >= error_limit_ ) {
       WriteErrorsToFile();
       throw Exception( err_type, source.c_str(), msg );
   }

 } // end Note


/**
    Combines multiple message strings into a single one
*/
void ErrorHandler::Note( CSMP_MESSAGE err_type, const string& source,
                         const string& message1, const string& message2 )
 {
     string  msg(message1);
     msg +=" ";
     msg += message2;
     Note( err_type, source, msg );
   
 } // end




static void print( const multimap<string,string>& m )
 {
     for ( multimap<string,string>::const_iterator
           it=m.begin(); it!=m.end(); it++ )
       cerr << (*it).first << endl << (*it).second << endl << endl;
 }



/**

To print messages of a specific type, such as INFO, as a list ordered by
the object and method names from which the messages originated. This is 
useful, for instance, to test whether a new object performed in the 
expected way during a complex simulation. 

Apart from PrintInfos() there are methods which print warnings 
(PrintWarnings()), and for errors. 

*/
void ErrorHandler::PrintInfos() const
 {
    cout <<"\nErrorHandler::PrintInfos:"<< endl;
    print( minfos_ );
 }
 
 
void ErrorHandler::PrintWarnings() const
 {
    cout <<"\nErrorHandler::PrintWarnings:"<< endl;
    print( mwarnings_ );
 }
 
 
void ErrorHandler::PrintErrors() const
 {
    cout <<"\nErrorHandler::PrintErrors:"<< endl;
    print( merrors_ );
 }



/**

The standard CSmP interface used to list the state of the object.
Here, all recorded messages are printed on 'stdout' in chronological
sequence. 

*/
void ErrorHandler::Out() const
 {
    cerr <<"\nErrorHandler::Out:"<< endl;
    cerr <<"errors: "<< errors_ <<", warnings: "<< warnings_ <<", infos: "<< minfos_.size() << endl;
     
    for ( const auto& [time, message] : error_sequence_ )
      cerr << time <<"  "<< message << endl;
 }



} // end namespace csmp












 
