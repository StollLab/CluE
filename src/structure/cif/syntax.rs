use crate::clue_errors::CluEError;

use std::borrow::Cow;
use std::collections::HashMap;

// This module reads the syntax of CIF 1.1 files:
// S. R. Hall, F. H. Allen, and I. D. Brown, Acta Cryst. A47, 655 (1991),
// DOI 10.1107/S010876739101067X;
// https://www.iucr.org/resources/cif/spec/version1.1/cifsyntax
// A file is a list of data blocks (data_<name>), each holding data items:
// a data name (_tag) followed by its value, or a loop_ of data names
// followed by their values, row by row.
// Files that start with the magic code #\#CIF_2.0 are read with the CIF 2.0
// syntax: J. C. Bernstein et al., J. Appl. Cryst. 49, 277 (2016),
// DOI 10.1107/S1600576715021871. Its rules are implemented as in the lexer
// of the public-domain CIF API (cif-api 0.4.2, extras/cif_scanner.l), since
// the specification could not be read when this was written:
// - quoted strings end at the first matching quote, on the same line;
// - triple-quoted strings ('''...''' and """...""") may span lines;
// - [ ] { } end unquoted strings and delimit lists [v1 v2 ...] and tables
//   {'key':value ...}, whose keys are quoted strings followed directly by a
//   colon.
// Text fields are read as in CIF 1.1 in both versions; the CIF 2.0 text
// prefix and line folding conventions are not applied.

// The magic code that starts a CIF 2.0 file.
const CIF_2_MAGIC: &str = "#\\#CIF_2.0";

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `CifVersion` is the version of the CIF syntax a file is read with.
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub enum CifVersion{
  V1_1,
  V2_0,
}
//------------------------------------------------------------------------------
/// `Delimiter` is how a text value was written: without delimiters, in
/// single or double quotes, in triple single or double quotes (CIF 2.0), or
/// as a text field between lines starting with a semicolon.
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub enum Delimiter{
  Bare,
  SingleQuote,
  DoubleQuote,
  TripleSingleQuote,
  TripleDoubleQuote,
  TextField,
}
//------------------------------------------------------------------------------
/// `Value` is the value of a data item.
/// `Unknown` is a bare `?`, and `Inapplicable` a bare `.`; quoted, they
/// are the text "?" and ".".
/// `List` and `Table` are the lists and tables of CIF 2.0; table entries
/// keep the order of the file.
#[derive(Debug,Clone,PartialEq)]
pub enum Value<'a>{
  Text(Cow<'a,str>,Delimiter),
  Unknown,
  Inapplicable,
  List(Vec::<Value<'a>>),
  Table(Vec::<(Cow<'a,str>,Value<'a>)>),
}
//------------------------------------------------------------------------------
impl Value<'_>{
  /// This function returns `true` if the value is unknown (`?`) or
  /// inapplicable (`.`).
  pub fn is_null(&self) -> bool{
    matches!(self, Value::Unknown | Value::Inapplicable)
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if the value is a CIF 2.0 list or table.
  pub fn is_compound(&self) -> bool{
    matches!(self, Value::List(_) | Value::Table(_))
  }
  //----------------------------------------------------------------------------
  /// This function returns the text of the value, or `None` if the value is
  /// unknown (`?`), inapplicable (`.`), a list, or a table.
  pub fn as_str(&self) -> Option<&str>{
    match self{
      Value::Text(text,_) => Some(text),
      _ => None,
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns the value as a number, without its standard
  /// uncertainty in parentheses ("16.644(2)" is 16.644), or `None` if the
  /// value is unknown, inapplicable, or not a CIF number.
  /// CIF numbers are integers or decimals with an optional sign and an
  /// optional exponent, such as "-3", "0.5", ".5", "5.", or "1.2e-3".
  pub fn as_f64(&self) -> Option<f64>{
    parse_cif_number(self.as_str()?)
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// This function returns the CIF number in `text`, without its standard
// uncertainty, or `None` if `text` is not a CIF number.
fn parse_cif_number(text: &str) -> Option<f64>{
  // Standard uncertainty, such as "(12)".
  let number = match text.strip_suffix(')'){
    Some(rest) => {
      let (number, uncertainty) = rest.rsplit_once('(')?;
      if uncertainty.is_empty()
        || !uncertainty.bytes().all(|c| c.is_ascii_digit())
      {
        return None;
      }
      number
    },
    None => text,
  };

  // Mantissa: an optional sign, then digits with at most one decimal point,
  // and at least one digit.
  let bytes = number.as_bytes();
  let mut idx = 0;
  if matches!(bytes.first(), Some(b'+') | Some(b'-')){
    idx += 1;
  }
  let mut n_digits = 0;
  let mut has_point = false;
  while idx < bytes.len(){
    match bytes[idx]{
      b'0'..=b'9' => n_digits += 1,
      b'.' if !has_point => has_point = true,
      _ => break,
    }
    idx += 1;
  }
  if n_digits == 0{
    return None;
  }

  // Exponent: e or E, an optional sign, and at least one digit.
  if idx < bytes.len(){
    if !matches!(bytes[idx], b'e' | b'E'){
      return None;
    }
    idx += 1;
    if matches!(bytes.get(idx), Some(b'+') | Some(b'-')){
      idx += 1;
    }
    let exponent = &bytes[idx..];
    if exponent.is_empty() || !exponent.iter().all(|c| c.is_ascii_digit()){
      return None;
    }
  }

  number.parse::<f64>().ok().filter(|x| x.is_finite())
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `Loop` holds the data names of a `loop_` and its values, row by row.
/// `lines` holds the line of each value, and `line` the line of `loop_`.
#[derive(Debug,Clone,PartialEq)]
pub struct Loop<'a>{
  tags: Vec::<String>,
  values: Vec::<Value<'a>>,
  lines: Vec::<usize>,
  line: usize,
}
//------------------------------------------------------------------------------
impl<'a> Loop<'a>{
  /// This function returns the data names of the loop, in lower case.
  pub fn tags(&self) -> &[String]{
    &self.tags
  }
  //----------------------------------------------------------------------------
  /// This function returns the number of rows of the loop.
  pub fn n_rows(&self) -> usize{
    self.values.len()/self.tags.len()
  }
  //----------------------------------------------------------------------------
  /// This function returns the line of `loop_`.
  pub fn line(&self) -> usize{
    self.line
  }
  //----------------------------------------------------------------------------
  /// This function returns the column of data name `tag` (in any case),
  /// or `None` if the loop does not have that data name.
  pub fn column_index(&self, tag: &str) -> Option<usize>{
    let tag = tag.to_lowercase();
    self.tags.iter().position(|t| *t == tag)
  }
  //----------------------------------------------------------------------------
  /// This function returns the value in row `row` and column `column`.
  /// It panics if the row or column is out of range.
  pub fn value(&self, row: usize, column: usize) -> &Value<'a>{
    assert!(column < self.tags.len());
    &self.values[row*self.tags.len() + column]
  }
  //----------------------------------------------------------------------------
  /// This function returns the line of the value in row `row` and column
  /// `column`.
  /// It panics if the row or column is out of range.
  pub fn value_line(&self, row: usize, column: usize) -> usize{
    assert!(column < self.tags.len());
    self.lines[row*self.tags.len() + column]
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `Column` is the list of values of one data name: the column of a loop, or
/// the value of a data item outside a loop, as a column with one row.
#[derive(Debug,Clone,Copy)]
pub struct Column<'b,'a>{
  values: &'b [Value<'a>],
  lines: &'b [usize],
  stride: usize,
  offset: usize,
}
//------------------------------------------------------------------------------
impl<'b,'a> Column<'b,'a>{
  /// This function returns the number of values in the column.
  pub fn len(&self) -> usize{
    self.values.len()/self.stride
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if the column has no values.
  pub fn is_empty(&self) -> bool{
    self.len() == 0
  }
  //----------------------------------------------------------------------------
  /// This function returns the value in row `row`, or `None` if the row is
  /// out of range.
  pub fn get(&self, row: usize) -> Option<&'b Value<'a>>{
    if row >= self.len(){
      return None;
    }
    self.values.get(row*self.stride + self.offset)
  }
  //----------------------------------------------------------------------------
  /// This function returns the line of the value in row `row`, or `None` if
  /// the row is out of range.
  pub fn line(&self, row: usize) -> Option<usize>{
    if row >= self.len(){
      return None;
    }
    self.lines.get(row*self.stride + self.offset).copied()
  }
  //----------------------------------------------------------------------------
  /// This function returns an iterator over the values of the column.
  pub fn iter(&self) -> impl Iterator<Item = &'b Value<'a>> + 'b{
    self.values.iter().skip(self.offset).step_by(self.stride)
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// `ItemRef` locates a data item in a `DataBlock`: the index of a value
// outside a loop, or the loop and column of a looped data item.
#[derive(Debug,Clone,Copy,PartialEq)]
enum ItemRef{
  Single(usize),
  Looped{loop_index: usize, column: usize},
}
//------------------------------------------------------------------------------
/// `DataBlock` holds the data items of a `data_` block.
/// Data names are matched without regard to case.
/// `line` is the line of the `data_` header.
#[derive(Debug,Clone,PartialEq)]
pub struct DataBlock<'a>{
  name: &'a str,
  line: usize,
  items: HashMap::<String,ItemRef>,
  single_values: Vec::<Value<'a>>,
  single_lines: Vec::<usize>,
  loops: Vec::<Loop<'a>>,
}
//------------------------------------------------------------------------------
impl<'a> DataBlock<'a>{
  // This function returns an empty data block.
  fn new(name: &'a str, line: usize) -> Self{
    DataBlock{
      name,
      line,
      items: HashMap::<String,ItemRef>::new(),
      single_values: Vec::<Value>::new(),
      single_lines: Vec::<usize>::new(),
      loops: Vec::<Loop>::new(),
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns the name of the data block, as written after
  /// `data_`.
  pub fn name(&self) -> &'a str{
    self.name
  }
  //----------------------------------------------------------------------------
  /// This function returns the line of the `data_` header.
  pub fn line(&self) -> usize{
    self.line
  }
  //----------------------------------------------------------------------------
  /// This function returns the loops of the data block.
  pub fn loops(&self) -> &[Loop<'a>]{
    &self.loops
  }
  //----------------------------------------------------------------------------
  /// This function returns `true` if the data block has data name `tag`,
  /// in any case.
  pub fn contains(&self, tag: &str) -> bool{
    self.items.contains_key(&tag.to_lowercase())
  }
  //----------------------------------------------------------------------------
  /// This function returns the first data name of `aliases` that the data
  /// block has, or `None` if it has none of them.
  /// Use it for data names with several spellings, such as `_cell.length_a`
  /// and `_cell_length_a`.
  pub fn find_tag<'t>(&self, aliases: &[&'t str]) -> Option<&'t str>{
    aliases.iter().find(|tag| self.contains(tag)).copied()
  }
  //----------------------------------------------------------------------------
  /// This function returns the values of data name `tag` (in any case) as a
  /// column, or `None` if the data block does not have it.
  /// A data item outside a loop is a column with one value.
  pub fn column(&self, tag: &str) -> Option<Column<'_,'a>>{
    match self.items.get(&tag.to_lowercase())?{
      ItemRef::Single(idx) => Some(Column{
          values: &self.single_values[*idx..=*idx],
          lines: &self.single_lines[*idx..=*idx],
          stride: 1,
          offset: 0,
      }),
      ItemRef::Looped{loop_index, column} => {
        let lp = &self.loops[*loop_index];
        Some(Column{
          values: &lp.values,
          lines: &lp.lines,
          stride: lp.tags.len(),
          offset: *column,
        })
      },
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns the value of data name `tag` (in any case) if it
  /// has exactly one value: a data item outside a loop, or in a loop with
  /// one row.
  /// It returns `None` if the data block does not have the data name, or if
  /// it is in a loop with several rows (see `column()`).
  pub fn value(&self, tag: &str) -> Option<&Value<'a>>{
    let column = self.column(tag)?;
    if column.len() != 1{
      return None;
    }
    column.get(0)
  }
  //----------------------------------------------------------------------------
  /// This function returns the loop of data name `tag` (in any case), or
  /// `None` if the data block does not have it or if it is not in a loop.
  pub fn loop_of(&self, tag: &str) -> Option<&Loop<'a>>{
    match self.items.get(&tag.to_lowercase())?{
      ItemRef::Looped{loop_index, ..} => Some(&self.loops[*loop_index]),
      ItemRef::Single(_) => None,
    }
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `Document` holds the data blocks of a CIF file, in file order.
#[derive(Debug,Clone,PartialEq)]
pub struct Document<'a>{
  version: CifVersion,
  blocks: Vec::<DataBlock<'a>>,
}
//------------------------------------------------------------------------------
impl<'a> Document<'a>{
  /// This function reads `text`, the contents of the CIF file `filename`,
  /// with the CIF 2.0 syntax if its first line is the magic code 
  /// `#\#CIF_2.0` (see `is_cif_2()`), and with the CIF 1.1 syntax otherwise.
  /// `filename` is only used in error messages.
  /// A leading UTF-8 byte order mark is ignored, and lines may end in
  /// "\n" or "\r\n".
  /// Save frames are skipped, since they are used by dictionaries, not by
  /// data files.
  /// It errs if the file does not follow the syntax of its version.
  pub fn parse(text: &'a str, filename: &str) -> Result<Self,CluEError>{
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let version = if is_cif_2(text.as_bytes()){
      CifVersion::V2_0
    }else{
      CifVersion::V1_1
    };

    let mut parser = Parser{
      lexer: Lexer{text, pos: 0, line: 1, filename, version},
      pending: None,
    };
    let blocks = parser.parse_blocks()?;

    Ok(Document{version, blocks})
  }
  //----------------------------------------------------------------------------
  /// This function returns the CIF version the file was read with.
  pub fn version(&self) -> CifVersion{
    self.version
  }
  //----------------------------------------------------------------------------
  /// This function returns the data blocks, in file order.
  pub fn blocks(&self) -> &[DataBlock<'a>]{
    &self.blocks
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function reads the file `filename` into a `String` for
/// `Document::parse()`.
/// CIF 1.1 files are ASCII; bytes that are not valid UTF-8, such as Latin-1
/// letters in author names, are replaced by U+FFFD, so that such files can
/// still be read.
/// CIF 2.0 files must be UTF-8, so it errs at the line of the first byte 
/// that is not.
pub fn read_cif_text(filename: &str) -> Result<String,CluEError>{
  let bytes = match std::fs::read(filename){
    Ok(bytes) => bytes,
    Err(err) => return Err(CluEError::CannotOpenFile(
          filename.to_string(), err.to_string())),
  };
  match String::from_utf8(bytes){
    Ok(text) => Ok(text),
    Err(err) => {
      let bytes = err.as_bytes();
      let without_bom = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes);
      if is_cif_2(without_bom){
        let valid = err.utf8_error().valid_up_to();
        let line = bytes[..valid].iter().filter(|&&c| c == b'\n').count() + 1;
        return Err(CluEError::CifSyntax(filename.to_string(), line,
              "a CIF 2.0 file must be UTF-8, but this line is not".to_string()));
      }
      Ok(String::from_utf8_lossy(bytes).into_owned())
    },
  }
}
//------------------------------------------------------------------------------
/// This function returns `true` if `text`, without a byte order mark, 
/// starts with the CIF 2.0 magic code `#\#CIF_2.0` (in this case), followed
/// by whitespace or the end of the text.
pub fn is_cif_2(text: &[u8]) -> bool{
  match text.strip_prefix(CIF_2_MAGIC.as_bytes()){
    Some(rest) => rest.first().is_none_or(|&c| is_whitespace(c)),
    None => false,
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// `Token` is a token of the CIF syntax.
// `DataBlock` and `SaveFrame` hold the name after `data_` or `save_`;
// a `SaveFrame` without a name ends a save frame.
#[derive(Debug,Clone,PartialEq)]
enum Token<'a>{
  Tag(&'a str),
  Value(Value<'a>),
  DataBlock(&'a str),
  Loop,
  SaveFrame(&'a str),
  Global,
  Stop,
}
//------------------------------------------------------------------------------
// This function returns `true` for the whitespace that separates tokens.
fn is_whitespace(c: u8) -> bool{
  matches!(c, b' ' | b'\t' | b'\n' | b'\r')
}
//------------------------------------------------------------------------------
// `Lexer` splits `text` into tokens.
// `pos` is the byte position in `text`, and `line` the line (from 1) at
// `pos`.
// Every delimiter of the syntax is ASCII, so byte positions next to a
// delimiter are character boundaries.
struct Lexer<'a,'f>{
  text: &'a str,
  pos: usize,
  line: usize,
  filename: &'f str,
  version: CifVersion,
}
//------------------------------------------------------------------------------
impl<'a> Lexer<'a,'_>{
  // This function returns a syntax error at line `line`.
  fn error(&self, line: usize, reason: &str) -> CluEError{
    CluEError::CifSyntax(self.filename.to_string(), line, reason.to_string())
  }
  //----------------------------------------------------------------------------
  // This function returns `true` if `pos` is at the start of a line.
  fn at_line_start(&self) -> bool{
    self.pos == 0 || self.text.as_bytes()[self.pos - 1] == b'\n'
  }
  //----------------------------------------------------------------------------
  // This function moves past whitespace and comments.
  fn skip_whitespace_and_comments(&mut self){
    let bytes = self.text.as_bytes();
    while self.pos < bytes.len(){
      match bytes[self.pos]{
        b'\n' => {
          self.line += 1;
          self.pos += 1;
        },
        c if is_whitespace(c) => self.pos += 1,
        b'#' => {
          while self.pos < bytes.len() && bytes[self.pos] != b'\n'{
            self.pos += 1;
          }
        },
        _ => return,
      }
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the next token and its line, or `None` at the end
  // of the text.
  fn next_token(&mut self) -> Result<Option<(Token<'a>,usize)>,CluEError>{
    self.skip_whitespace_and_comments();
    let bytes = self.text.as_bytes();
    if self.pos >= bytes.len(){
      return Ok(None);
    }
    let line = self.line;

    let token = match (bytes[self.pos], self.version){
      (b';', _) if self.at_line_start() => self.text_field()?,
      (quote @ (b'\'' | b'"'), CifVersion::V1_1) 
        => self.quoted_string(quote)?,
      (b'\'' | b'"' | b'[' | b'{', CifVersion::V2_0) 
        => Token::Value(self.value_2()?),
      (close @ (b']' | b'}'), CifVersion::V2_0) => return Err(self.error(
            line, &format!("{} closes no list or table", close as char))),
      (_, CifVersion::V2_0) => {
        let token = self.bare_word();
        if matches!(self.text.as_bytes().get(self.pos), Some(b'[' | b'{')){
          return Err(self.error(line, "a list or table must be separated \
from the value before it by whitespace"));
        }
        token
      },
      (_, CifVersion::V1_1) => self.bare_word(),
    };
    Ok(Some((token, line)))
  }
  //----------------------------------------------------------------------------
  // This function reads a value that starts with a quote, [, or {, or 
  // inside a list or table, any value (CIF 2.0).
  fn value_2(&mut self) -> Result<Value<'a>,CluEError>{
    let bytes = self.text.as_bytes();
    let line = self.line;
    let value = match bytes[self.pos]{
      b';' if self.at_line_start() => match self.text_field()?{
        Token::Value(value) => return Ok(value),
        _ => unreachable!("text_field() returns a value"),
      },
      quote @ (b'\'' | b'"') => self.quoted_string_2(quote)?.0,
      b'[' => self.list()?,
      b'{' => self.table()?,
      _ => match self.bare_word(){
        Token::Value(value) => value,
        _ => return Err(self.error(line, "a data name or reserved word \
cannot be a value in a list or table")),
      },
    };
    self.check_value_end(line)?;
    Ok(value)
  }
  //----------------------------------------------------------------------------
  // This function errs if the value that ended at `pos` (which started on
  // line `line`) is not followed by whitespace, the end of the text, ], or }
  // (CIF 2.0).
  fn check_value_end(&self, line: usize) -> Result<(),CluEError>{
    match self.text.as_bytes().get(self.pos){
      None => Ok(()),
      Some(&c) if is_whitespace(c) || c == b']' || c == b'}' => Ok(()),
      Some(&c) => Err(self.error(line, &format!("a value is followed by \
\"{}\" without whitespace", c as char))),
    }
  }
  //----------------------------------------------------------------------------
  // This function reads a string in the quotes `quote` or in triple quotes
  // (CIF 2.0), and returns it with the line it started on.
  // A string in single quotes ends at the next quote `quote` and cannot
  // span lines; a string in triple quotes ends at the next three quotes 
  // and can span lines. There are no escapes.
  fn quoted_string_2(&mut self, quote: u8) 
    -> Result<(Value<'a>,usize),CluEError>
  {
    let bytes = self.text.as_bytes();
    let line = self.line;
    let triple = [quote; 3];
    if bytes[self.pos..].starts_with(&triple){
      let start = self.pos + 3;
      let delimiter_text = if quote == b'\''{ "'''" }else{ "\"\"\"" };
      let Some(offset) = self.text[start..].find(delimiter_text) else{
        return Err(self.error(line, &format!("the string that starts here \
with {} is not closed", delimiter_text)));
      };
      let end = start + offset;
      self.line += self.text[start..end].matches('\n').count();
      self.pos = end + 3;
      let delimiter = if quote == b'\''{
        Delimiter::TripleSingleQuote
      }else{
        Delimiter::TripleDoubleQuote
      };
      return Ok((Value::Text(Cow::Borrowed(&self.text[start..end]), 
            delimiter), line));
    }

    let start = self.pos + 1;
    let mut idx = start;
    while idx < bytes.len(){
      match bytes[idx]{
        b'\n' | b'\r' => break,
        c if c == quote => {
          self.pos = idx + 1;
          let delimiter = if quote == b'\''{
            Delimiter::SingleQuote
          }else{
            Delimiter::DoubleQuote
          };
          return Ok((Value::Text(Cow::Borrowed(&self.text[start..idx]), 
                delimiter), line));
        },
        _ => idx += 1,
      }
    }
    Err(self.error(line, &format!(
          "the string that starts with {} is not closed on this line",
          quote as char)))
  }
  //----------------------------------------------------------------------------
  // This function reads a list, [v1 v2 ...] (CIF 2.0).
  fn list(&mut self) -> Result<Value<'a>,CluEError>{
    let line = self.line;
    self.pos += 1;
    let mut values = Vec::<Value>::new();
    loop{
      self.skip_whitespace_and_comments();
      match self.text.as_bytes().get(self.pos){
        None => return Err(self.error(line, 
              "the list that starts here has no closing ]")),
        Some(b']') => {
          self.pos += 1;
          return Ok(Value::List(values));
        },
        Some(b'}') => return Err(self.error(self.line, 
              "} closes no table inside a list")),
        Some(_) => values.push(self.value_2()?),
      }
    }
  }
  //----------------------------------------------------------------------------
  // This function reads a table, {'key':value ...} (CIF 2.0). A key is a 
  // string in quotes or triple quotes, followed directly by a colon; 
  // whitespace may follow the colon.
  fn table(&mut self) -> Result<Value<'a>,CluEError>{
    let line = self.line;
    self.pos += 1;
    let mut entries = Vec::<(Cow<'a,str>,Value)>::new();
    loop{
      self.skip_whitespace_and_comments();
      let bytes = self.text.as_bytes();
      let key_line = self.line;
      let key = match bytes.get(self.pos){
        None => return Err(self.error(line, 
              "the table that starts here has no closing }")),
        Some(b'}') => {
          self.pos += 1;
          return Ok(Value::Table(entries));
        },
        Some(&quote @ (b'\'' | b'"')) => {
          match self.quoted_string_2(quote)?.0{
            Value::Text(key, _) => key,
            _ => unreachable!("quoted_string_2() returns text"),
          }
        },
        Some(_) => return Err(self.error(key_line, 
              "a table key must be a string in quotes")),
      };
      if self.text.as_bytes().get(self.pos) != Some(&b':'){
        return Err(self.error(key_line, &format!("the table key \"{}\" must \
be followed directly by a colon", key)));
      }
      self.pos += 1;
      self.skip_whitespace_and_comments();
      match self.text.as_bytes().get(self.pos){
        None | Some(b'}') | Some(b']') => return Err(self.error(key_line, 
              &format!("the table key \"{}\" has no value", key))),
        Some(_) => {
          let value = self.value_2()?;
          entries.push((key, value));
        },
      }
    }
  }
  //----------------------------------------------------------------------------
  // This function reads a text field: the text after a semicolon at the
  // start of a line, up to the end of the line before the next line that
  // starts with a semicolon.
  // "\r\n" line ends in the text are returned as "\n".
  fn text_field(&mut self) -> Result<Token<'a>,CluEError>{
    let start = self.pos + 1;
    let Some(offset) = self.text[start..].find("\n;") else{
      return Err(self.error(self.line,
            "the text field that starts here has no closing semicolon"));
    };
    let newline = start + offset;
    let mut content = &self.text[start..newline];
    content = content.strip_suffix('\r').unwrap_or(content);

    self.line += self.text[self.pos..=newline].matches('\n').count();
    self.pos = newline + 2;

    let text = if content.contains('\r'){
      Cow::Owned(content.replace("\r\n", "\n"))
    }else{
      Cow::Borrowed(content)
    };
    Ok(Token::Value(Value::Text(text, Delimiter::TextField)))
  }
  //----------------------------------------------------------------------------
  // This function reads a string in the quotes `quote`.
  // The string ends at a matching quote followed by whitespace or the end
  // of the text, so it can contain the quote itself, as in 'O'Brien'.
  // It cannot span lines.
  fn quoted_string(&mut self, quote: u8) -> Result<Token<'a>,CluEError>{
    let bytes = self.text.as_bytes();
    let start = self.pos + 1;
    let mut idx = start;
    while idx < bytes.len(){
      match bytes[idx]{
        b'\n' | b'\r' => break,
        c if c == quote
          && (idx + 1 == bytes.len() || is_whitespace(bytes[idx + 1])) =>
        {
          self.pos = idx + 1;
          let delimiter = if quote == b'\''{
            Delimiter::SingleQuote
          }else{
            Delimiter::DoubleQuote
          };
          return Ok(Token::Value(Value::Text(
                  Cow::Borrowed(&self.text[start..idx]), delimiter)));
        },
        _ => idx += 1,
      }
    }
    Err(self.error(self.line, &format!(
          "the string that starts with {} is not closed on this line",
          quote as char)))
  }
  //----------------------------------------------------------------------------
  // This function reads a token without delimiters: a data name, a reserved
  // word (data_, loop_, save_, global_, stop_, in any case), `?`, `.`, or a
  // bare value.
  // In CIF 2.0, [ ] { } also end the token.
  fn bare_word(&mut self) -> Token<'a>{
    let bytes = self.text.as_bytes();
    let start = self.pos;
    let is_end = |c: u8| is_whitespace(c) || (self.version == CifVersion::V2_0
        && matches!(c, b'[' | b']' | b'{' | b'}'));
    while self.pos < bytes.len() && !is_end(bytes[self.pos]){
      self.pos += 1;
    }
    let word = &self.text[start..self.pos];

    // The prefixes are ASCII, so the slices below are on char boundaries.
    let has_prefix = |prefix: &str| word.len() >= prefix.len()
      && word.as_bytes()[..prefix.len()].eq_ignore_ascii_case(
          prefix.as_bytes());

    if word.starts_with('_'){
      Token::Tag(word)
    }else if has_prefix("data_"){
      Token::DataBlock(&word[5..])
    }else if has_prefix("save_"){
      Token::SaveFrame(&word[5..])
    }else if word.eq_ignore_ascii_case("loop_"){
      Token::Loop
    }else if word.eq_ignore_ascii_case("global_"){
      Token::Global
    }else if word.eq_ignore_ascii_case("stop_"){
      Token::Stop
    }else if word == "?"{
      Token::Value(Value::Unknown)
    }else if word == "."{
      Token::Value(Value::Inapplicable)
    }else{
      Token::Value(Value::Text(Cow::Borrowed(word), Delimiter::Bare))
    }
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// `Parser` builds data blocks from the tokens of `lexer`; `pending` holds a
// token that was read ahead.
struct Parser<'a,'f>{
  lexer: Lexer<'a,'f>,
  pending: Option<(Token<'a>,usize)>,
}
//------------------------------------------------------------------------------
impl<'a> Parser<'a,'_>{
  // This function returns the next token and its line.
  fn next(&mut self) -> Result<Option<(Token<'a>,usize)>,CluEError>{
    match self.pending.take(){
      Some(token) => Ok(Some(token)),
      None => self.lexer.next_token(),
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the next token if it is a value, and leaves any
  // other token to be read next.
  fn next_value(&mut self) -> Result<Option<(Value<'a>,usize)>,CluEError>{
    match self.next()?{
      Some((Token::Value(value), line)) => Ok(Some((value, line))),
      other => {
        self.pending = other;
        Ok(None)
      },
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the next token if it is a data name, and leaves
  // any other token to be read next.
  fn next_tag(&mut self) -> Result<Option<&'a str>,CluEError>{
    match self.next()?{
      Some((Token::Tag(tag), _)) => Ok(Some(tag)),
      other => {
        self.pending = other;
        Ok(None)
      },
    }
  }
  //----------------------------------------------------------------------------
  // This function returns a syntax error at line `line`.
  fn error(&self, line: usize, reason: &str) -> CluEError{
    self.lexer.error(line, reason)
  }
  //----------------------------------------------------------------------------
  // This function reads all data blocks.
  fn parse_blocks(&mut self) -> Result<Vec::<DataBlock<'a>>,CluEError>{
    let mut blocks = Vec::<DataBlock>::new();
    // The line of the open save frame.
    let mut save_frame: Option<usize> = None;

    while let Some((token, line)) = self.next()?{
      // Save frames are skipped, up to the closing save_.
      if save_frame.is_some(){
        match token{
          Token::SaveFrame("") => save_frame = None,
          Token::SaveFrame(_) => return Err(self.error(line,
                "a save frame cannot start inside another save frame")),
          Token::DataBlock(_) => return Err(self.error(line,
                "a data block cannot start inside a save frame")),
          _ => (),
        }
        continue;
      }

      match token{
        Token::DataBlock(name) => {
          if name.is_empty(){
            return Err(self.error(line, "data_ has no block name"));
          }
          let lower_case_name = name.to_lowercase();
          if blocks.iter().any(|block| 
              block.name.to_lowercase() == lower_case_name)
          {
            return Err(self.error(line, &format!(
                    "the data block name \"{}\" is used twice", name)));
          }
          blocks.push(DataBlock::new(name, line));
        },
        Token::SaveFrame("") => return Err(self.error(line,
              "save_ closes a save frame, but no save frame is open")),
        Token::SaveFrame(_) => {
          if blocks.is_empty(){
            return Err(self.error(line,
                  "a save frame must be inside a data block"));
          }
          save_frame = Some(line);
        },
        Token::Global => return Err(self.error(line,
              "global_ blocks are not part of the CIF syntax")),
        Token::Stop => return Err(self.error(line,
              "stop_ is not part of the CIF syntax")),
        Token::Loop => {
          if blocks.is_empty(){
            return Err(self.error(line,
                  "loop_ appears before the first data_ block"));
          }
          let lp = self.parse_loop(line)?;
          if let Some(block) = blocks.last_mut(){
            add_loop(block, lp, &self.lexer)?;
          }
        },
        Token::Tag(tag) => {
          if blocks.is_empty(){
            return Err(self.error(line, &format!(
                    "{} appears before the first data_ block", tag)));
          }
          let Some((value, value_line)) = self.next_value()? else{
            return Err(self.error(line, &format!("{} has no value", tag)));
          };
          if let Some(block) = blocks.last_mut(){
            add_item(block, tag, value, line, value_line, &self.lexer)?;
          }
        },
        Token::Value(_) => return Err(self.error(line,
              "this value does not follow a data name or loop_")),
      }
    }

    if let Some(line) = save_frame{
      return Err(self.error(line, 
            "the save frame that starts here has no closing save_"));
    }
    Ok(blocks)
  }
  //----------------------------------------------------------------------------
  // This function reads the data names and values of a loop_ at line 
  // `line`.
  fn parse_loop(&mut self, line: usize) -> Result<Loop<'a>,CluEError>{
    let mut tags = Vec::<String>::new();
    while let Some(tag) = self.next_tag()?{
      tags.push(tag.to_lowercase());
    }
    if tags.is_empty(){
      return Err(self.error(line, "loop_ has no data names"));
    }

    let mut values = Vec::<Value>::new();
    let mut lines = Vec::<usize>::new();
    while let Some((value, value_line)) = self.next_value()?{
      values.push(value);
      lines.push(value_line);
    }
    if values.is_empty(){
      return Err(self.error(line, "loop_ has no values"));
    }
    if !values.len().is_multiple_of(tags.len()){
      let plural = |n: usize, noun: &str| if n == 1{
        format!("{} {}", n, noun)
      }else{
        format!("{} {}s", n, noun)
      };
      return Err(self.error(line, &format!(
              "loop_ has {}, which is not a whole number of rows of its {}",
              plural(values.len(), "value"), plural(tags.len(), "data name"))));
    }

    Ok(Loop{tags, values, lines, line})
  }
  //----------------------------------------------------------------------------
}
//------------------------------------------------------------------------------
// This function adds the data item `tag` with value `value` to `block`.
// `line` is the line of the data name, and `value_line` that of the value.
fn add_item<'a>(block: &mut DataBlock<'a>, tag: &str, value: Value<'a>,
    line: usize, value_line: usize, lexer: &Lexer) -> Result<(),CluEError>
{
  let tag = tag.to_lowercase();
  if block.items.contains_key(&tag){
    return Err(lexer.error(line, &format!(
            "the data name {} is used twice in data block \"{}\"",
            tag, block.name)));
  }
  block.items.insert(tag, ItemRef::Single(block.single_values.len()));
  block.single_values.push(value);
  block.single_lines.push(value_line);
  Ok(())
}
//------------------------------------------------------------------------------
// This function adds the loop `lp` to `block`.
fn add_loop<'a>(block: &mut DataBlock<'a>, lp: Loop<'a>, lexer: &Lexer)
  -> Result<(),CluEError>
{
  let loop_index = block.loops.len();
  for (column, tag) in lp.tags.iter().enumerate(){
    if block.items.contains_key(tag){
      return Err(lexer.error(lp.line, &format!(
              "the data name {} is used twice in data block \"{}\"",
              tag, block.name)));
    }
    block.items.insert(tag.clone(), ItemRef::Looped{loop_index, column});
  }
  block.loops.push(lp);
  Ok(())
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  //----------------------------------------------------------------------------
  // This function returns the text value `text` with delimiter `delimiter`.
  fn text(text: &str, delimiter: Delimiter) -> Value<'_>{
    Value::Text(Cow::Borrowed(text), delimiter)
  }
  //----------------------------------------------------------------------------
  // This function reads `cif` and returns its only data block.
  fn single_block(cif: &str) -> DataBlock<'_>{
    let document = Document::parse(cif, "test.cif").unwrap();
    assert_eq!(document.blocks().len(), 1);
    document.blocks[0].clone()
  }
  //----------------------------------------------------------------------------
  // This function returns the line and reason of a `CifSyntax` error from
  // reading `cif`.
  fn syntax_error(cif: &str) -> (usize,String){
    match Document::parse(cif, "test.cif"){
      Err(CluEError::CifSyntax(file, line, reason)) => {
        assert_eq!(file, "test.cif");
        (line, reason)
      },
      other => panic!("expected a syntax error for {:?}, got {:?}", 
          cif, other),
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_quoted_strings(){
    let block = single_block("data_q\n\
_a 'O'Brien'\n\
_b \"x'y\"\n\
_c 'a b'\n\
_d '#not a comment'\n\
_e 'it's' # comment\n\
_f ''\n");
    let value = |tag: &str| block.value(tag).unwrap().clone();
    assert_eq!(value("_a"), text("O'Brien", Delimiter::SingleQuote));
    assert_eq!(value("_b"), text("x'y", Delimiter::DoubleQuote));
    assert_eq!(value("_c"), text("a b", Delimiter::SingleQuote));
    assert_eq!(value("_d"), text("#not a comment", Delimiter::SingleQuote));
    assert_eq!(value("_e"), text("it's", Delimiter::SingleQuote));
    assert_eq!(value("_f"), text("", Delimiter::SingleQuote));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_unclosed_quoted_string(){
    let (line, reason) = syntax_error("data_q\n_a 1\n_b 'abc\n'\n");
    assert_eq!(line, 3);
    assert!(reason.contains("not closed"), "{}", reason);

    // A quote followed by a non-blank character does not close the string.
    let (line, _) = syntax_error("data_q\n_b 'abc'd\n");
    assert_eq!(line, 2);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_text_fields(){
    // The indentation of the second line is part of the text.
    let cif = concat!("data_t\n_a\n;first line\n",
      "  second line; not the end\n;\n_b\n;\n;\n_c 1\n");
    let block = single_block(cif);
    assert_eq!(block.value("_a").unwrap(), 
        &text("first line\n  second line; not the end", Delimiter::TextField));
    assert_eq!(block.value("_b").unwrap(), &text("", Delimiter::TextField));
    assert_eq!(block.column("_c").unwrap().line(0), Some(9));

    // "\r\n" line ends give the same values.
    let crlf = cif.replace('\n', "\r\n");
    let crlf_block = single_block(&crlf);
    for tag in ["_a", "_b", "_c"]{
      assert_eq!(crlf_block.value(tag), block.value(tag));
      assert_eq!(crlf_block.column(tag).unwrap().line(0), 
          block.column(tag).unwrap().line(0));
    }

    // A semicolon inside a line does not start a text field.
    let block = single_block("data_t\n_a x;y\n_b ;z\n");
    assert_eq!(block.value("_a").unwrap(), &text("x;y", Delimiter::Bare));
    assert_eq!(block.value("_b").unwrap(), &text(";z", Delimiter::Bare));

    let (line, reason) = syntax_error("data_t\n_a 1\n_b\n;abc\ndef\n");
    assert_eq!(line, 4);
    assert!(reason.contains("no closing semicolon"), "{}", reason);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_loops(){
    // Rows may span lines, as in the _atom_type loop of SHELXL files.
    let block = single_block("data_l\n\
loop_\n\
 _atom_type_symbol\n\
 _atom_type_description\n\
 _atom_type_scat_source\n\
 'C'  'C'\n\
 'International Tables Vol C'\n\
 'H'  'H'\n\
 'International Tables Vol C'\n\
_cell_length_a 16.644(2)\n");
    let lp = block.loop_of("_atom_type_symbol").unwrap();
    assert_eq!(lp.tags(), ["_atom_type_symbol", "_atom_type_description",
        "_atom_type_scat_source"]);
    assert_eq!(lp.n_rows(), 2);
    assert_eq!(lp.line(), 2);
    let column = lp.column_index("_ATOM_TYPE_SCAT_SOURCE").unwrap();
    assert_eq!(column, 2);
    assert_eq!(lp.value(1, column), 
        &text("International Tables Vol C", Delimiter::SingleQuote));
    assert_eq!(lp.value_line(1, column), 9);

    let symbols = block.column("_atom_type_symbol").unwrap();
    assert_eq!(symbols.len(), 2);
    assert_eq!(symbols.iter().map(|v| v.as_str().unwrap())
        .collect::<Vec::<&str>>(), ["C", "H"]);
    assert_eq!(symbols.get(2), None);
    assert_eq!(symbols.line(1), Some(8));

    // A looped data item has a single value only if the loop has one row.
    assert_eq!(block.value("_atom_type_symbol"), None);
    assert_eq!(block.value("_cell_length_a").unwrap().as_f64(), Some(16.644));
    assert!(block.loop_of("_cell_length_a").is_none());
    let single = block.loop_of("_x");
    assert!(single.is_none());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_loop_errors(){
    let (line, reason) = syntax_error("data_l\nloop_\n_a\n_b\n1 2\n3\n_c 4\n");
    assert_eq!(line, 2);
    assert!(reason.contains("3 values") && reason.contains("2 data names"),
        "{}", reason);

    let (line, reason) = syntax_error("data_l\n_c 1\nloop_\n1 2\n");
    assert_eq!(line, 3);
    assert!(reason.contains("no data names"), "{}", reason);

    let (line, reason) = syntax_error("data_l\nloop_\n_a\n_b\ndata_m\n");
    assert_eq!(line, 2);
    assert!(reason.contains("no values"), "{}", reason);

    // A data name that follows the data names of a loop is in the loop.
    let (line, reason) = syntax_error("data_l\nloop_\n_a\n_b\n_c 1\n");
    assert_eq!(line, 2);
    assert!(reason.contains("has 1 value,") && reason.contains("3 data names"),
        "{}", reason);

    // A loop ends at the next loop_, so one loop_ cannot follow another 
    // without values.
    let (line, _) = syntax_error("data_l\nloop_\n_a\nloop_\n_b\n1\n");
    assert_eq!(line, 2);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_unknown_and_inapplicable_values(){
    let block = single_block("data_n\n_a ?\n_b .\n_c '?'\n_d \".\"\n_e ?x\n");
    assert_eq!(block.value("_a"), Some(&Value::Unknown));
    assert_eq!(block.value("_b"), Some(&Value::Inapplicable));
    assert!(block.value("_a").unwrap().is_null());
    assert!(block.value("_b").unwrap().is_null());
    assert_eq!(block.value("_a").unwrap().as_str(), None);
    assert_eq!(block.value("_b").unwrap().as_f64(), None);
    assert_eq!(block.value("_c"), Some(&text("?", Delimiter::SingleQuote)));
    assert_eq!(block.value("_d"), Some(&text(".", Delimiter::DoubleQuote)));
    assert!(!block.value("_c").unwrap().is_null());
    assert_eq!(block.value("_e"), Some(&text("?x", Delimiter::Bare)));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_numbers(){
    for (number, expected) in [
      ("16.644(2)", Some(16.644)),
      ("293(2)", Some(293.0)),
      ("-0.5", Some(-0.5)),
      ("+3", Some(3.0)),
      (".5", Some(0.5)),
      ("5.", Some(5.0)),
      ("1.2e3", Some(1.2e3)),
      ("1.2E-3(4)", Some(1.2e-3)),
      ("-7e+2", Some(-7e2)),
      ("0", Some(0.0)),
      ("", None),
      (".", None),
      ("-", None),
      ("abc", None),
      ("1.2(", None),
      ("1.2(3", None),
      ("1.2()", None),
      ("1.2(a)", None),
      ("(3)", None),
      ("1.2.3", None),
      ("1e", None),
      ("1e+", None),
      ("e5", None),
      ("nan", None),
      ("inf", None),
      ("infinity", None),
      ("1e999", None),
      (" 1", None),
      ("1 ", None),
      ("0x10", None),
      ("1_000", None),
    ]{
      assert_eq!(parse_cif_number(number), expected, "{:?}", number);
    }
    // Quoted numbers are read too.
    assert_eq!(text("2.5(1)", Delimiter::SingleQuote).as_f64(), Some(2.5));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_comments_and_bare_values(){
    let block = single_block("# A comment before the block.\n\
data_c # a comment after the header\n\
_a a#b   # a comment\n\
_b loop_x\n\
_c data\n\
#_d 1\n\
_e [Fe(CN)6]\n");
    assert_eq!(block.value("_a"), Some(&text("a#b", Delimiter::Bare)));
    assert_eq!(block.value("_b"), Some(&text("loop_x", Delimiter::Bare)));
    assert_eq!(block.value("_c"), Some(&text("data", Delimiter::Bare)));
    assert!(!block.contains("_d"));
    assert_eq!(block.value("_e"), Some(&text("[Fe(CN)6]", Delimiter::Bare)));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_data_names_ignore_case(){
    let block = single_block("data_c\n_Cell.Length_A 10.0\n\
loop_\n_ATOM_SITE.ID\n1\n2\n");
    assert!(block.contains("_cell.length_a"));
    assert!(block.contains("_CELL.LENGTH_A"));
    assert_eq!(block.value("_cell.length_a").unwrap().as_f64(), Some(10.0));
    assert_eq!(block.column("_atom_site.id").unwrap().len(), 2);
    assert_eq!(block.loop_of("_atom_site.id").unwrap().tags(), 
        ["_atom_site.id"]);

    assert_eq!(block.find_tag(&["_cell_length_a", "_cell.length_a"]), 
        Some("_cell.length_a"));
    assert_eq!(block.find_tag(&["_cell.length_a", "_cell_length_a"]), 
        Some("_cell.length_a"));
    assert_eq!(block.find_tag(&["_cell_length_b"]), None);
    assert!(block.column("_cell_length_b").is_none());
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_repeated_data_names(){
    for (cif, line) in [
      ("data_r\n_a 1\n_A 2\n", 3),
      ("data_r\n_a 1\nloop_\n_b\n_A\n1 2\n", 3),
      ("data_r\nloop_\n_a\n1\nloop_\n_a\n2\n", 5),
      ("data_r\nloop_\n_a\n_a\n1 2\n", 2),
    ]{
      let (error_line, reason) = syntax_error(cif);
      assert_eq!(error_line, line, "{:?}", cif);
      assert!(reason.contains("used twice"), "{}", reason);
    }
    // The same data name in different data blocks is allowed.
    let document = Document::parse("data_a\n_a 1\ndata_b\n_a 2\n", "t.cif")
      .unwrap();
    assert_eq!(document.blocks().len(), 2);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_data_blocks(){
    let document = Document::parse("data_first\n_a 1\n\
DATA_Second\nloop_\n_b\n1\n2\n\ndata_third\n", "t.cif").unwrap();
    assert_eq!(document.version(), CifVersion::V1_1);
    let blocks = document.blocks();
    assert_eq!(blocks.iter().map(|b| b.name()).collect::<Vec::<&str>>(), 
        ["first", "Second", "third"]);
    assert_eq!(blocks.iter().map(|b| b.line()).collect::<Vec::<usize>>(), 
        [1, 3, 9]);
    assert!(blocks[0].contains("_a") && !blocks[0].contains("_b"));
    assert_eq!(blocks[1].loops().len(), 1);
    assert!(blocks[2].loops().is_empty() && !blocks[2].contains("_a"));

    let (line, reason) = syntax_error("data_a\n_x 1\ndata_A\n");
    assert_eq!(line, 3);
    assert!(reason.contains("used twice"), "{}", reason);

    let (line, reason) = syntax_error("data_a\n_x 1\ndata_\n");
    assert_eq!(line, 3);
    assert!(reason.contains("no block name"), "{}", reason);

    // An empty file has no data blocks.
    for cif in ["", "# only a comment\n", "\n\n"]{
      assert!(Document::parse(cif, "t.cif").unwrap().blocks().is_empty());
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_items_outside_data_blocks(){
    for cif in ["_a 1\ndata_a\n", "loop_\n_a\n1\ndata_a\n", "1\n"]{
      let (line, reason) = syntax_error(cif);
      assert_eq!(line, 1, "{:?}", cif);
      assert!(reason.contains("before the first data_ block") 
          || reason.contains("does not follow"), "{}", reason);
    }

    let (line, reason) = syntax_error("data_a\n_a\n_b 2\n");
    assert_eq!(line, 2);
    assert!(reason.contains("_a has no value"), "{}", reason);

    let (line, reason) = syntax_error("data_a\n_a\n");
    assert_eq!(line, 2);
    assert!(reason.contains("_a has no value"), "{}", reason);

    let (line, reason) = syntax_error("data_a\n_a 1 2\n");
    assert_eq!(line, 2);
    assert!(reason.contains("does not follow"), "{}", reason);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_save_frames_are_skipped(){
    let block = single_block("data_s\n_a 1\n\
save_frame\n_a 2\nloop_\n_b\nx y\n_c\n;\ntext\n;\nsave_\n\
_b 3\n");
    assert_eq!(block.value("_a").unwrap().as_f64(), Some(1.0));
    assert_eq!(block.value("_b").unwrap().as_f64(), Some(3.0));
    assert!(!block.contains("_c"));
    assert!(block.loops().is_empty());

    for (cif, line, reason) in [
      ("data_s\nsave_a\n_a 1\n", 2, "no closing save_"),
      ("data_s\nsave_a\nsave_b\n", 3, "inside another save frame"),
      ("data_s\nsave_a\ndata_t\n", 3, "inside a save frame"),
      ("data_s\nsave_\n", 2, "no save frame is open"),
      ("save_a\nsave_\n", 1, "inside a data block"),
    ]{
      let (error_line, error_reason) = syntax_error(cif);
      assert_eq!(error_line, line, "{:?}", cif);
      assert!(error_reason.contains(reason), "{}", error_reason);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_global_and_stop_are_errors(){
    for (cif, word) in [("data_g\nglobal_\n", "global_"), 
        ("data_g\nloop_\n_a\n1\nSTOP_\n", "stop_")]
    {
      let (_, reason) = syntax_error(cif);
      assert!(reason.contains(word), "{}", reason);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_byte_order_mark_and_cif_2_magic(){
    let block = single_block("\u{feff}data_b\n_a 1\n");
    assert_eq!(block.name(), "b");
    assert_eq!(block.line(), 1);

    // The magic code on the first line, after an optional byte order mark,
    // selects CIF 2.0.
    for cif in ["#\\#CIF_2.0\ndata_a\n_a 1\n",
        "\u{feff}#\\#CIF_2.0\r\ndata_a\n_a 1\n", "#\\#CIF_2.0 text\ndata_a\n_a 1\n",
        "#\\#CIF_2.0"]
    {
      let document = Document::parse(cif, "v2.cif").unwrap();
      assert_eq!(document.version(), CifVersion::V2_0, "{:?}", cif);
    }

    // The magic code is a comment on any other line, in another case, or
    // followed by other characters, and the CIF 1.1 magic code is a
    // comment.
    for cif in ["data_a\n#\\#CIF_2.0\n_a 1\n", "#\\#CIF_1.1\ndata_a\n_a 1\n",
        " #\\#CIF_2.0\ndata_a\n_a 1\n", "#\\#cif_2.0\ndata_a\n_a 1\n",
        "#\\#CIF_2.01\ndata_a\n_a 1\n"]
    {
      let document = Document::parse(cif, "v1.cif").unwrap();
      assert_eq!(document.version(), CifVersion::V1_1, "{:?}", cif);
      assert_eq!(document.blocks()[0].value("_a").unwrap().as_f64(),
          Some(1.0));
    }
  }
  //----------------------------------------------------------------------------
  // This function reads `cif` as a CIF 2.0 file and returns its only data
  // block.
  fn single_block_2(cif: &str) -> DataBlock<'_>{
    let document = Document::parse(cif, "test.cif").unwrap();
    assert_eq!(document.version(), CifVersion::V2_0);
    assert_eq!(document.blocks().len(), 1);
    document.blocks[0].clone()
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cif_2_quoted_strings(){
    const MAGIC: &str = "#\\#CIF_2.0\n";
    // 'O'Brien' is one value in CIF 1.1, and an error in CIF 2.0, where the
    // string 'O' ends at the second quote.
    let block = single_block("data_a\n_name 'O'Brien'\n");
    assert_eq!(block.value("_name").unwrap().as_str(), Some("O'Brien"));
    let (line, _) = syntax_error(&format!("{}data_a\n_name 'O'Brien'\n",
          MAGIC));
    assert_eq!(line, 3);

    let cif = format!("{}data_a\n_s 'a b'\n_d \"a'b\"\n\
_e ''\n_u 'a\"'\n", MAGIC);
    let block = single_block_2(&cif);
    assert_eq!(block.value("_s").unwrap(), &text("a b", Delimiter::SingleQuote));
    assert_eq!(block.value("_d").unwrap(), &text("a'b", Delimiter::DoubleQuote));
    assert_eq!(block.value("_e").unwrap(), &text("", Delimiter::SingleQuote));
    assert_eq!(block.value("_u").unwrap(), &text("a\"", Delimiter::SingleQuote));

    // Quotes after the first character of an unquoted value are part of
    // the value, in both versions.
    let cif = "data_a\n_b a'b\n_c a\"b\n";
    let cif_2 = format!("{}{}", MAGIC, cif);
    for block in [single_block(cif), single_block_2(&cif_2)]{
      assert_eq!(block.value("_b").unwrap(), &text("a'b", Delimiter::Bare));
      assert_eq!(block.value("_c").unwrap(), &text("a\"b", Delimiter::Bare));
    }

    // A quoted string cannot span lines.
    let (line, _) = syntax_error(&format!("{}data_a\n_s 'a\nb'\n", MAGIC));
    assert_eq!(line, 3);

    // Triple quotes span lines and can hold quotes, semicolons and #.
    let cif = format!("{}data_a\n_t '''x 'y' \"z\"\n\
;not a text field # not a comment\n'' ''' _n 1\n_u \"\"\"a''b\"\"\"\n", MAGIC);
    let block = single_block_2(&cif);
    assert_eq!(block.value("_t").unwrap(), &text("x 'y' \"z\"\n\
;not a text field # not a comment\n'' ", Delimiter::TripleSingleQuote));
    assert_eq!(block.value("_n").unwrap().as_f64(), Some(1.0));
    assert_eq!(block.line(), 2);
    assert_eq!(block.value("_u").unwrap(),
        &text("a''b", Delimiter::TripleDoubleQuote));
    let (line, reason) = syntax_error(&format!("{}data_a\n_x 1\n_t '''abc\n\n",
          MAGIC));
    assert_eq!(line, 4);
    assert!(reason.contains("not closed"), "{}", reason);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cif_2_lists_and_tables(){
    const MAGIC: &str = "#\\#CIF_2.0\n";
    let number = |x: &'static str| text(x, Delimiter::Bare);
    let cif = format!("{}data_a\n_e []\n_l [1 2 3]\n\
_n [1 [2 3]]\n_t {{'a':1 \"b\":[x y] '''c''': {{'d':?}}}}\n\
_m [ 'q r' # comment\n  . ]\n", MAGIC);
    let block = single_block_2(&cif);
    assert_eq!(block.value("_e").unwrap(), &Value::List(vec![]));
    assert_eq!(block.value("_l").unwrap(), &Value::List(vec![number("1"),
        number("2"), number("3")]));
    assert_eq!(block.value("_n").unwrap(), &Value::List(vec![number("1"),
        Value::List(vec![number("2"), number("3")])]));
    assert_eq!(block.value("_t").unwrap(), &Value::Table(vec![
        (Cow::Borrowed("a"), number("1")),
        (Cow::Borrowed("b"), Value::List(vec![number("x"), number("y")])),
        (Cow::Borrowed("c"), Value::Table(vec![(Cow::Borrowed("d"),
            Value::Unknown)]))]));
    assert_eq!(block.value("_m").unwrap(), &Value::List(vec![
        text("q r", Delimiter::SingleQuote), Value::Inapplicable]));
    let list = block.value("_l").unwrap();
    assert!(list.is_compound() && !list.is_null());
    assert_eq!((list.as_str(), list.as_f64()), (None, None));

    // A list is one value in a loop row.
    let cif = format!("{}data_a\nloop_\n_k\n_v\n\
1 [a b]\n2 {{'x':y}}\n", MAGIC);
    let block = single_block_2(&cif);
    let lp = block.loop_of("_k").unwrap();
    assert_eq!(lp.n_rows(), 2);
    assert_eq!(lp.value(1, 1), &Value::Table(vec![(Cow::Borrowed("x"),
        number("y"))]));

    // [ ] { } end unquoted values in CIF 2.0; in CIF 1.1 they are text.
    let cif = format!("{}data_a\n_l [a]\n", MAGIC);
    let block = single_block_2(&cif);
    assert_eq!(block.value("_l").unwrap(), &Value::List(vec![number("a")]));
    let block = single_block("data_a\n_l [a]\n_t {x}\n");
    assert_eq!(block.value("_l").unwrap(), &number("[a]"));
    assert_eq!(block.value("_t").unwrap(), &number("{x}"));

    // Errors, with a part of the reason, so that each case fails for the
    // reason given in its comment.
    for (cif, line, reason) in [
      ("data_a\n_l [1 _x\n", 3, "data name or reserved word"),
      ("data_a\n_l [1 2\n", 3, "no closing ]"),
      ("data_a\n_t {a:1}\n", 3, "key must be a string in quotes"),
      ("data_a\n_t {'a' :1}\n", 3, "followed directly by a colon"),
      ("data_a\n_t {'a':}\n", 3, "has no value"),
      ("data_a\n_l [1}\n", 3, "} closes no table"),
      ("data_a\n_l 1]\n", 3, "] closes no list"),
      ("data_a\n_l x[1]\n", 3, "separated from the value before it"),
      ("data_a\n_l [1]x\n", 3, "followed by \"x\" without whitespace"),
      ("data_a\n_l 'a'b\n", 3, "followed by \"b\" without whitespace"),
    ]{
      let (error_line, error_reason) = syntax_error(&format!("{}{}", MAGIC,
            cif));
      assert_eq!(error_line, line, "{:?}", cif);
      assert!(error_reason.contains(reason), "{:?}: {}", cif, error_reason);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_cif_2_names_and_text_fields(){
    const MAGIC: &str = "#\\#CIF_2.0\n";
    // Non-ASCII block and data names, compared without case.
    let cif = format!("{}data_Bl\u{f6}ck\n_\u{c4}tom 1\n", MAGIC);
    let block = single_block_2(&cif);
    assert_eq!(block.name(), "Bl\u{f6}ck");
    assert_eq!(block.value("_\u{e4}TOM").unwrap().as_f64(), Some(1.0));

    // A text field inside a list.
    let cif = format!("{}data_a\n_l [\n;line 1\nline 2\n;\n\
x]\n", MAGIC);
    let block = single_block_2(&cif);
    assert_eq!(block.value("_l").unwrap(), &Value::List(vec![
        text("line 1\nline 2", Delimiter::TextField),
        text("x", Delimiter::Bare)]));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_read_cif_text(){
    assert!(matches!(read_cif_text("assets/no_such_file.cif"),
        Err(CluEError::CannotOpenFile(..))));

    // Bytes that are not UTF-8 are replaced.
    let path = std::env::temp_dir().join(format!(
          "clue_oxide_test_latin1_{}.cif", std::process::id()));
    std::fs::write(&path, b"data_a\n_author 'J\xf6rg'\n_x 1\n").unwrap();
    let filename = path.to_str().unwrap();
    let cif = read_cif_text(filename).unwrap();
    std::fs::remove_file(&path).unwrap();
    let block = single_block(&cif);
    assert_eq!(block.value("_author").unwrap().as_str(), Some("J\u{fffd}rg"));
    assert_eq!(block.value("_x").unwrap().as_f64(), Some(1.0));

    // CIF 2.0 files must be UTF-8.
    std::fs::write(&path, b"#\\#CIF_2.0\ndata_a\n_author 'J\xf6rg'\n_x 1\n")
      .unwrap();
    let result = read_cif_text(filename);
    std::fs::remove_file(&path).unwrap();
    assert!(matches!(result, Err(CluEError::CifSyntax(_, 3, _))), "{:?}",
        result);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_read_shelxl_cif(){
    // A core CIF file written by SHELXL-97, with mixed "\n" and "\r\n" line
    // ends, text fields, and loops with rows over two lines.
    let filename = "assets/VO(TCPP-Zn2-bpy).cif";
    let cif = read_cif_text(filename).unwrap();
    let document = Document::parse(&cif, filename).unwrap();
    assert_eq!(document.blocks().len(), 1);
    let block = &document.blocks()[0];
    assert_eq!(block.name(), "1");

    assert_eq!(block.value("_cell_length_a").unwrap().as_f64(), Some(16.644));
    assert_eq!(block.value("_cell_length_c").unwrap().as_f64(), Some(13.854));
    assert_eq!(block.value("_cell_angle_gamma").unwrap().as_f64(), 
        Some(90.0));
    assert_eq!(block.value("_symmetry_space_group_name_h-m").unwrap()
        .as_str(), Some("P4"));

    let symops = block.column("_symmetry_equiv_pos_as_xyz").unwrap();
    assert_eq!(symops.iter().map(|v| v.as_str().unwrap())
        .collect::<Vec::<&str>>(), ["x, y, z", "-x, -y, z", "-y, x, z", 
        "y, -x, z"]);

    let atom_sites = block.loop_of("_atom_site_label").unwrap();
    assert_eq!(atom_sites.n_rows(), 39);
    assert_eq!(atom_sites.tags().len(), 13);
    let labels = block.column("_atom_site_label").unwrap();
    assert_eq!(labels.get(0).unwrap().as_str(), Some("C1"));
    assert_eq!(labels.get(38).unwrap().as_str(), Some("V2"));
    assert_eq!(block.column("_atom_site_aniso_label").unwrap().len(), 29);

    let bonds = block.loop_of("_geom_bond_atom_site_label_1").unwrap();
    assert_eq!(bonds.n_rows(), 70);
    let symmetry = bonds.column_index("_geom_bond_site_symmetry_2").unwrap();
    assert_eq!(bonds.value(0, symmetry), &Value::Inapplicable);
    let distance = bonds.column_index("_geom_bond_distance").unwrap();
    assert_eq!(bonds.value(0, distance).as_f64(), Some(1.374));

    let details = block.value("_refine_special_details").unwrap();
    let Value::Text(details, Delimiter::TextField) = details else{
      panic!("expected a text field, got {:?}", details);
    };
    assert!(details.contains("Refinement of F^2^ against ALL reflections."));
    assert!(!details.contains('\r'));
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
