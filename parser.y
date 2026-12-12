%{
#include<stdio.h>
#include<stdlib.h>
#include<string.h>

#include "gmp.h"
#include "bison.gmp_expr.h"

void gmp_expr_lex_init(char * str);
bool gmp_expr_lex_terminate(void);

int yylex();
int yyerror(const char *s);

#define STACK_SIZE 20
static mpz_t stack[STACK_SIZE]; // this static data is not thread-safe
static mpz_ptr stack_ptr = stack[0];
static bool gmp_expr_valid = false;

static unsigned long ul_log2(unsigned long t)
{
   // log(0) = 0
   if (t == 0) return 0;
   // rounded down logarithm base 2
   return  63 - __builtin_clzll(t);
}

%}

%define api.prefix {gmp_expr}
%file-prefix "bison.gmp_expr"

/* token type */
%union {
char *str;
int lval;
}

/* token declaration */
%token <str> NUMBER
%token OPEN_B CLOSE_B ADD SUB MUL DIV EXP FACT PRIM INVALID

%%

calclist:
 sum { if (mpz_cmp_ui(stack_ptr, 0) < 0) yyerror("negative expression"); 
       mpz_set(stack[0], stack_ptr); }
 ;
sum: factor
 | sum ADD factor { stack_ptr--; mpz_add(stack_ptr, stack_ptr, stack_ptr+1); }
 | sum SUB factor { stack_ptr--; mpz_sub(stack_ptr, stack_ptr, stack_ptr+1); }
 ;
factor: exp
 | factor MUL exp { stack_ptr--; 
                    if (mpz_sizeinbase(stack_ptr, 2) + mpz_sizeinbase(stack_ptr+1, 2) > (1ull << 36))  yyerror("multiplication overflow");  // result too large for 16GB RAM
                    if (gmp_expr_valid)
                    {
                        mpz_mul(stack_ptr, stack_ptr, stack_ptr+1); 
                    } 
                    else
                    {
                        mpz_set_ui(stack_ptr, 1);
                    }
                  }
 | factor DIV exp { if (mpz_cmp_ui(stack_ptr, 0) == 0) yyerror("division by 0"); 
                    stack_ptr--; 
                    if (gmp_expr_valid)
                    {
                    mpz_fdiv_q(stack_ptr, stack_ptr, stack_ptr+1); 
                    }
                    else
                    {
                        mpz_set_ui(stack_ptr, 1);
                    }
                  }
 ;
exp: sterm 
 | sterm EXP exp { stack_ptr--;
                   if (mpz_cmp_si(stack_ptr, 2) >= 0 || mpz_cmp_si(stack_ptr, -2) <= 0)
                   {
                       if (mpz_cmp_si(stack_ptr+1, 0) < 0) yyerror("negative exponent"); 
                       if (mpz_sizeinbase(stack_ptr+1, 2) >= 36 ) yyerror("exponent overflow"); 
                       if (ul_log2(mpz_sizeinbase(stack_ptr, 2)) + ul_log2(mpz_get_ui(stack_ptr+1)) + 2 >= 36) yyerror("exponentation overflow");   // result too large for 16GB RAM
                       if (gmp_expr_valid)
                       {
                         mpz_pow_ui(stack_ptr, stack_ptr, mpz_get_ui(stack_ptr+1)); 
                       } 
                       else
                       {
                        mpz_set_ui(stack_ptr, 1);
                       }
                   }
                   else
                   {
	 		switch(mpz_get_si(stack_ptr)) // bases = -1,0,1, raised to the power of any signed exponent
                        {   
                           case -1: mpz_set_si(stack_ptr, (mpz_get_ui(stack_ptr + 1) & 1) ? -1 : 1); break;  // (-1) ^ x == 1 if x even and -1 if x odd
                           case 0: mpz_set_si(stack_ptr, mpz_sgn(stack_ptr + 1) == 0 ? 1 : 0); break;  // 0^x == 0 except 0^0 == 1
                           case 1: mpz_set_si(stack_ptr, 1); break;   // 1^x == 1
                        }
                   }
                 }
 ;
sterm: term
 | ADD term { }
 | SUB term { mpz_neg(stack_ptr, stack_ptr); }
 ;
term: INVALID { yyerror("invalid input"); }
 | NUMBER { if (stack_ptr - stack[0] >= STACK_SIZE - 1) yyerror("expression overflow"); 
            stack_ptr++; int v = mpz_set_str(stack_ptr, $1, 0); if (v) yyerror("invalid number representation"); }
 | OPEN_B sum CLOSE_B
 | term FACT { if (mpz_sgn(stack_ptr) < 0) yyerror("negative factorial");
                if (mpz_sizeinbase(stack_ptr, 2) >= 29) yyerror("factorial overflow");   // 10GB RAM needed
                if (gmp_expr_valid)
                {
                mpz_fac_ui(stack_ptr, mpz_get_ui(stack_ptr)); 
                }
                else
                {
                mpz_set_ui(stack_ptr, 1);
                }
              }
 | term PRIM { if (mpz_sgn(stack_ptr) < 0) yyerror("negative primorial");
                if (mpz_sizeinbase(stack_ptr, 2) >= 33) yyerror("primorial overflow");   // 10GB ram needed
                if (gmp_expr_valid)
                {
                mpz_primorial_ui(stack_ptr, mpz_get_ui(stack_ptr)); 
                }
                else
                {
                mpz_set_ui(stack_ptr, 1);
                }
              }
 ;

%%

static int number_parse(const char *s)
{
	const char *YYMARKER = 0;

{
	char yych;
	yych = *s;
	switch (yych) {
		case '0': goto yy3;
		case '1':
		case '2':
		case '3':
		case '4':
		case '5':
		case '6':
		case '7':
		case '8':
		case '9': goto yy4;
		default: goto yy1;
	}
yy1:
	++s;
yy2:
	{ return 1; }
yy3:
	yych = *(YYMARKER = ++s);
	switch (yych) {
		case 0x00: goto yy5;
		case '0':
		case '1':
		case '2':
		case '3':
		case '4':
		case '5':
		case '6':
		case '7': goto yy6;
		case 'B':
		case 'b': goto yy8;
		case 'X':
		case 'x': goto yy9;
		default: goto yy2;
	}
yy4:
	yych = *(YYMARKER = ++s);
	switch (yych) {
		case 0x00: goto yy5;
		case '0':
		case '1':
		case '2':
		case '3':
		case '4':
		case '5':
		case '6':
		case '7':
		case '8':
		case '9': goto yy10;
		default: goto yy2;
	}
yy5:
	++s;
	{ return 0; }
yy6:
	yych = *++s;
	switch (yych) {
		case 0x00: goto yy5;
		case '0':
		case '1':
		case '2':
		case '3':
		case '4':
		case '5':
		case '6':
		case '7': goto yy6;
		default: goto yy7;
	}
yy7:
	s = YYMARKER;
	goto yy2;
yy8:
	yych = *++s;
	if (yych <= 0x00) goto yy7;
	goto yy12;
yy9:
	yych = *++s;
	if (yych <= 0x00) goto yy7;
	goto yy14;
yy10:
	yych = *++s;
	switch (yych) {
		case 0x00: goto yy5;
		case '0':
		case '1':
		case '2':
		case '3':
		case '4':
		case '5':
		case '6':
		case '7':
		case '8':
		case '9': goto yy10;
		default: goto yy7;
	}
yy11:
	yych = *++s;
yy12:
	switch (yych) {
		case 0x00: goto yy5;
		case '0':
		case '1': goto yy11;
		default: goto yy7;
	}
yy13:
	yych = *++s;
yy14:
	switch (yych) {
		case 0x00: goto yy5;
		case '0':
		case '1':
		case '2':
		case '3':
		case '4':
		case '5':
		case '6':
		case '7':
		case '8':
		case '9':
		case 'A':
		case 'B':
		case 'C':
		case 'D':
		case 'E':
		case 'F':
		case 'a':
		case 'b':
		case 'c':
		case 'd':
		case 'e':
		case 'f': goto yy13;
		default: goto yy7;
	}
}

    return 2;
}

bool mpz_expression_parse(mpz_t n, char *str)
{
 gmp_expr_valid = true;
 // check a valid single number
 int v = number_parse(str);
 if (!v) v = mpz_set_str(n, str, 0); 
 if (v) 
 {
   // check an expression
   for (unsigned i = 0; i < STACK_SIZE; i++) { mpz_init(stack[i]); }
   stack_ptr = stack[0];
   gmp_expr_lex_init(str);
   yyparse();
   bool valid = gmp_expr_lex_terminate();
   mpz_set(n , stack[0]);
   for (unsigned i = 0; i < STACK_SIZE; i++) { mpz_clear (stack[i]); }
   if (!valid) yyerror("expression is not valid"); 
 }
 return gmp_expr_valid;
}

int yyerror(const char *s)
{
 fprintf(stderr,"Parsing error: %s\n",s);
 gmp_expr_valid = false;
 return 1;
}


