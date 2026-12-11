//! Serial numbers in file order (`structure.serials = "sequential"`,
//! `config::SerialNumbering`): the report of the serials of the structure
//! file that occur more than once or are not decimal numbers, and of the
//! atoms whose sequential serial differs from the serial of the file.

use crate::structure::infer_bonds::{count_with_noun, singular_or_plural};

use std::collections::HashMap;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `SerialRenumbering` counts the records of a structure file (PDB
/// ATOM/HETATM records, mmCIF `_atom_site` rows) that were numbered in file
/// order, the serials of the file that occur more than once, the records
/// without a serial of the file that is a decimal number, and the records
/// whose sequential serial differs from the serial of the file, which
/// `serials` selections would select under `structure.serials = "file"`.
/// `records` names the records, and `field` the serial of the file, in
/// messages.
#[derive(Debug,Clone,PartialEq)]
pub struct SerialRenumbering{
  records: &'static str,
  field: &'static str,
  pub n_records: usize,
  /// The number of serials of the file that occur more than once, and the
  /// first of them to occur a second time.
  pub n_repeated: usize,
  pub first_repeated: Option<u32>,
  pub n_without_file_serial: usize,
  pub n_differing: usize,
  /// The first record whose serial differs: the serial of the file as
  /// written (trimmed) and the sequential serial.
  pub first_differing: Option<(String,u32)>,
  occurrences: HashMap::<u32,usize>,
}

impl SerialRenumbering{
  //----------------------------------------------------------------------------
  /// This function returns an empty `SerialRenumbering` whose messages name
  /// the records `records` (such as "ATOM/HETATM records") and the serial
  /// of the file `field` (such as "columns 7-11").
  pub fn new(records: &'static str, field: &'static str) -> Self{
    SerialRenumbering{records, field, n_records: 0, n_repeated: 0,
      first_repeated: None, n_without_file_serial: 0, n_differing: 0,
      first_differing: None, occurrences: HashMap::<u32,usize>::new()}
  }
  //----------------------------------------------------------------------------
  /// This function counts the next record, whose serial is written as
  /// `written` in the file and read as `file_serial` (`None` if it is not a
  /// decimal number) and whose sequential serial is `sequential`.
  pub fn add(&mut self, written: &str, file_serial: Option<u32>,
      sequential: u32)
  {
    self.n_records += 1;
    match file_serial{
      Some(serial) => {
        let count = self.occurrences.entry(serial).or_insert(0);
        *count += 1;
        if *count == 2{
          self.n_repeated += 1;
          if self.first_repeated.is_none(){
            self.first_repeated = Some(serial);
          }
        }
      },
      None => self.n_without_file_serial += 1,
    }
    if file_serial == Some(sequential){
      return;
    }
    self.n_differing += 1;
    if self.first_differing.is_none(){
      self.first_differing = Some((written.trim().to_string(), sequential));
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns a message about the serials of `filename` that
  /// occur more than once or are not decimal numbers, or `None` if there are
  /// none, so that a broken file, such as two files joined, is visible.
  pub fn repeated_message(&self, filename: &str) -> Option<String>{
    if self.n_repeated == 0 && self.n_without_file_serial == 0{
      return None;
    }
    let repeated = match self.first_repeated{
      Some(first) => format!("{} of the file ({}) {} more than once, the \
first {}", count_with_noun(self.n_repeated, "serial number", 
          "serial numbers"), self.field, 
        singular_or_plural(self.n_repeated, "occurs", "occur"), first),
      None => format!("no serial number of the file ({}) occurs more than \
once", self.field),
    };
    Some(format!("\"{}\" has {} {} in the selected model: {}, and {} of them \
{} no serial number that is a decimal number. With structure.serials = \
\"sequential\", they are numbered 1 to {} in file order. Check the file if \
this is not expected (for example, two structures in one file).",
      filename, self.n_records, self.records, repeated,
      self.n_without_file_serial, 
      singular_or_plural(self.n_without_file_serial, "has", "have"),
      self.n_records))
  }
  //----------------------------------------------------------------------------
  /// This function returns a message about the records of `filename` whose
  /// sequential serial differs from the serial of the file, or `None` if
  /// there are none.
  pub fn renumbering_message(&self, filename: &str) -> Option<String>{
    let (written, sequential) = self.first_differing.as_ref()?;
    let written = if written.is_empty(){
      "without a serial number".to_string()
    }else{
      format!("with the serial number \"{}\"", written)
    };
    Some(format!("The atoms of \"{}\" are numbered in file order \
(structure.serials = \"sequential\"): {} of {} {} have another serial number \
than in the file ({}), the first {}, which is number {}. require.serials, \
forbid.serials, bonded_to.serials, central_spin.position, and \
cluster_expansion.clustering.partition_table name atoms by the numbers in \
file order.", filename, self.n_differing, self.n_records, self.records,
      self.field, written, sequential))
  }
}

//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
#[cfg(test)]
mod tests{
  use super::*;

  //----------------------------------------------------------------------------
  #[test]
  fn test_serial_renumbering(){
    // Serials 1, 2 of the file: nothing to report.
    let mut renumbering = SerialRenumbering::new("ATOM/HETATM records",
        "columns 7-11");
    renumbering.add("1", Some(1), 1);
    renumbering.add("2", Some(2), 2);
    assert_eq!(renumbering.repeated_message("a.pdb"), None);
    assert_eq!(renumbering.renumbering_message("a.pdb"), None);

    // A gap, a repeated serial, and a serial that is not a number.
    renumbering.add("4", Some(4), 3);
    renumbering.add("1", Some(1), 4);
    renumbering.add("A0000", None, 5);
    renumbering.add("1", Some(1), 6);
    assert_eq!((renumbering.n_records, renumbering.n_repeated,
          renumbering.first_repeated, renumbering.n_without_file_serial,
          renumbering.n_differing), (6, 1, Some(1), 1, 4));
    assert_eq!(renumbering.repeated_message("a.pdb").unwrap(),
      "\"a.pdb\" has 6 ATOM/HETATM records in the selected model: 1 serial \
number of the file (columns 7-11) occurs more than once, the first 1, and 1 \
of them has no serial number that is a decimal number. With structure.serials = \
\"sequential\", they are numbered 1 to 6 in file order. Check the file if \
this is not expected (for example, two structures in one file).");
    assert_eq!(renumbering.renumbering_message("a.pdb").unwrap(),
      "The atoms of \"a.pdb\" are numbered in file order (structure.serials \
= \"sequential\"): 4 of 6 ATOM/HETATM records have another serial number \
than in the file (columns 7-11), the first with the serial number \"4\", \
which is number 3. require.serials, forbid.serials, bonded_to.serials, \
central_spin.position, and cluster_expansion.clustering.partition_table \
name atoms by the numbers in file order.");

    // A blank serial first.
    let mut renumbering = SerialRenumbering::new("_atom_site rows",
        "_atom_site.id");
    renumbering.add("  ", None, 1);
    assert!(renumbering.repeated_message("a.cif").unwrap()
        .contains("no serial number of the file (_atom_site.id) occurs more \
than once, and 1 of them has no serial number"));
    assert!(renumbering.renumbering_message("a.cif").unwrap()
        .contains("the first without a serial number, which is number 1"));
  }
}
