// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Standard_IO_Handler.h"
#include "Exception.h"

#include <iostream>
#include <limits>
#include <sstream>


using namespace std;

namespace csmp {

namespace {

/**
   Reads one answer of type T from stdin; the prompt has been printed by the caller.

   - If the read fails because the input does not fit T (e.g. text where a number is expected, possibly left behind
     by an earlier read elsewhere), the error state is cleared, the rest of the line is discarded and the prompt is
     printed again. Without this, every later read from cin would fail as well.
   - At the end of the input (stdin closed, or a file or pipe exhausted) no answer can ever arrive: a csmp::Exception
     is thrown instead of asking again.
*/
template<typename T>
T ReadAnswer( const char* method, const string& prompt )
 {
    T  value{};
    while ( !( cin >> value ) ) {
         if ( cin.eof() )
           throw csmp::Exception( FATAL_ERROR, method, "no answer to '" + prompt + "': end of input reached" );
         cin.clear();
         cin.ignore( numeric_limits<streamsize>::max(), '\n' );
         cout <<"\n(invalid input, please try again) "<< prompt <<" ";
      }
    return value;
 }

} // anonymous namespace

/**Default constructor

Establishes  Standard_IO_Handler-protocol.txt as protocol file
@author S.K. Matthai
*/
Standard_IO_Handler::Standard_IO_Handler()
  : protocol_file_("Standard_IO_Handler-protocol.txt")
  {
  }
  
/** Custom Constructor 

establishes protocol filename based on argument
@param doc_file Filename for protocol file
*/
Standard_IO_Handler::Standard_IO_Handler( const char* doc_file )
  : protocol_file_(doc_file)
  {
  }

///Default destructor
Standard_IO_Handler::~Standard_IO_Handler() 
 {
 }



/** Prompts the user for yes/no input

@param question Question to be asked
@param help_message text shown when the user answers '?' (default: the handler's default help)
@returns true if user replies 'y' or 'Y', false for 'n' or 'N'; any other answer repeats the question
@throw csmp::Exception at the end of the input (see ReadAnswer()), instead of asking forever
*/
bool Standard_IO_Handler::YesNo( const string& question, const char* help_message )
  {
    const char* help = help_message == nullptr ? default_help_.c_str() : help_message;
    const string prompt( question + " [y/n/?]" );

    bool answer{ false };
    for (;;) {
         cout << endl; // make sure cout buffer is flushed before printing question
         cout <<"\n"<< prompt <<" ";
         const char choice = ReadAnswer<char>( "Standard_IO_Handler::YesNo", prompt );
         if      ( choice == 'y' || choice == 'Y' ) { answer = true;  break; }
         else if ( choice == 'n' || choice == 'N' ) { answer = false; break; }
         else if ( choice == '?' )                  cout << help << endl;
      }

    string  communication(question);
    communication += " -> ";
    communication += answer ? "true." : "false.";
    input_output.push_back(communication);

    return answer;
  } // end yes_no





/** Documents outputs in logfile

@param info The text to be displayed if file was opened successfully

*/
void Standard_IO_Handler::Protocol( const char* info )
 {
    ofstream  ofs;
    string    s(protocol_file_);

    ofs.open ( s.c_str(), ios::out|ios::trunc );
    if ( !ofs.is_open() )
      {
         cout <<"\nStandard_IO_Handler::Protocol: ";
         cout <<"Cannot open documentation file !"<< endl;
         cout <<"\nPlease enter new filename: ";
         cin >> s;
       }
    ofs.open ( s.c_str(), ios::out|ios::trunc );
    if ( !ofs.is_open() ) 
      throw invalid_argument( (s="Standard_IO_Handler::Protocol: cannot open protocol file.") );
    else
    ofs << info << endl; 

    ofs.close();
   
 } // end protocoll





/** Documents outputs in logfile

@param info The text to be displayed if file was opened successfully
@param parameter Number to be displayed after successfully opening file

*/
void Standard_IO_Handler::Protocol( const char* info, double parameter )
  {
    ofstream  ofs;
    string    s(protocol_file_);

    ofs.open ( s.c_str(), ios::out|ios::trunc );
    if ( !ofs.is_open() )
      {
         cout <<"\nStandard_IO_Handler::Protocol: ";
         cout <<"Cannot open documentation file !"<< endl;
         cout <<"\nPlease enter new filename: ";
         cin >> s;
       }
    ofs.open ( s.c_str(), ios::out|ios::trunc );
    if ( !ofs.is_open() ) 
      throw invalid_argument( (s="Standard_IO_Handler::Protocol: cannot open protocol file.") );
    else
    ofs << info <<"\t\t" << parameter << endl; 

    ofs.close();
   } // end protocoll






/** Records user choice to the protocol cache

@param question The question that is to be prompted
@return The user input
@throw csmp::Exception at the end of the input; input that does not fit is rejected and the question repeated
*/

double Standard_IO_Handler::RecordChoice( const char* question )
 {
    cout <<"\n"<< question <<" ";
    const double result = ReadAnswer<double>( "Standard_IO_Handler::RecordChoice", question );

    string  communication(question);
    char    num[50];
    snprintf( num, sizeof(num), "%lf", result );
    communication += " -> ";
    communication += num;
    input_output.push_back(communication);
    
    return result;
 }                               





 /** Records user choice within a permitted range to the protocol cache

The range is appended to the question. A value outside [min,max] is rejected and the question repeated, as is
input that is not a number. Typical use: the range of a variable of the model, i.e. the minimum and maximum given in
the variables file,

@code
double min, max;
model.Database().RangeOf( "storativity", min, max );
const double storativity = io.RecordChoice( "Enter the storativity (Pa-1):", min, max );
@endcode

@param question The question that is to be prompted
@param min smallest permitted value
@param max largest permitted value
@return The user input, min <= input <= max
@throw csmp::Exception at the end of the input
*/
double Standard_IO_Handler::RecordChoice( const char* question, double min, double max )
 {
    ostringstream  prompt;
    prompt << question <<" ["<< min <<" to "<< max <<"]";
    cout <<"\n"<< prompt.str() <<" ";
    double result = ReadAnswer<double>( "Standard_IO_Handler::RecordChoice", prompt.str() );
    while ( !( result >= min && result <= max ) ) { // also rejects NaN
         cout <<"\n("<< result <<" is outside the permitted range, please try again) "<< prompt.str() <<" ";
         result = ReadAnswer<double>( "Standard_IO_Handler::RecordChoice", prompt.str() );
      }

    string  communication(question);
    char    num[50];
    snprintf( num, sizeof(num), "%lf", result );
    communication += " -> ";
    communication += num;
    input_output.push_back(communication);

    return result;
 }





/** Records user choice to the protocol cache

@param question The question that is to be prompted
@return The user input
@throw csmp::Exception at the end of the input; input that does not fit is rejected and the question repeated
*/

long Standard_IO_Handler::RecordIntChoice( const char* question )
 {
    cout <<"\n"<< question <<" ";
    const long result = ReadAnswer<long>( "Standard_IO_Handler::RecordIntChoice", question );

    string  communication(question);
    char    num[50];
    snprintf( num, sizeof(num), "%ld", result );
    communication += " -> ";
    communication += num;
    input_output.push_back(communication);
    
    return result;
 }                         




/** Records logical user choice to the protocol cache

@param question The question that is to be prompted
@return The boolean user input, true if 'yes'
@throw csmp::Exception at the end of the input (see YesNo())

*/
bool Standard_IO_Handler::RecordLogicalChoice( const char* question )
 {
    bool yes_or_no = YesNo(question);

    string  communication(question);
    communication += " -> ";
    if ( yes_or_no ) communication += "true.";
    else             communication += "false.";
    input_output.push_back(communication);
    
    return yes_or_no;
 }                               





/** Records literal user choice to the protocol cache

@param question The question that is to be prompted
@return The user's response, up to the first white space
@throw csmp::Exception at the end of the input

*/
string Standard_IO_Handler::RecordLiteralChoice( const char* question )
 {
    cout <<"\n"<< question <<" ";
    const string result = ReadAnswer<string>( "Standard_IO_Handler::RecordLiteralChoice", question );

    string  communication(question);
    communication += " answer -> ";
    communication += result;
    input_output.push_back(communication);
    
    return result;
 }                               


/** Records literal user choice to the protocol cache

@param question The question that is to be prompted
@return The user's response, including white spaces, up to carriage return
@throw csmp::Exception at the end of the input

*/
string Standard_IO_Handler::RecordMultipleLiteralChoice( const char* question )
 {
    cout <<"\n"<< question <<" ";
    string result;
    cin.ignore( 256, '\n' ); // required to get rid of '\n' in buffer when user pressed 'enter' key
    if ( !getline( cin, result ) )
      throw csmp::Exception( FATAL_ERROR, "Standard_IO_Handler::RecordMultipleLiteralChoice",
                             "no answer to '" + string( question ) + "': end of input reached" );

    string  communication(question);
    communication += " answer -> ";
    communication += result;
    input_output.push_back(communication);

    return result;
 }


/** Records argument to the protocol cache

@param info The information that is to be protocolled
*/

void  Standard_IO_Handler::RecordInformation( const string& info )
 {
    input_output.push_back(info);
 }





/** CSMP output feature

Out() returns all the internal data that Index needs to access 
variables. These include the type and placement of a variable in the 
finite element mesh and the associated data storage index.

*/
void Standard_IO_Handler::Out() const
 {
    ofstream  ofs( protocol_file_.c_str() );
    ofs <<"\nStandard_IO_Handler::Out: File '"<< protocol_file_ <<"'";
    
    ofs.setf(ios::scientific);
    long prec = ofs.precision(15U);
   
    for ( list<string>::const_iterator 
          it=input_output.begin(); it!=input_output.end(); it++ )
      ofs <<"\n"<< (*it);
    ofs << endl;

    ofs.unsetf( ios::scientific );
    ofs.precision(prec);
 }




/** Changes default help message for this handler

*/
void Standard_IO_Handler::SetDefaultHelp( const string& default_help ) {
    default_help_ = default_help;
}

} // end namespace csmp




