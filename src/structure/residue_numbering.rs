//! Residue numbers in file order (`structure.residue_numbers = "sequential"`,
//! `config::ResidueNumbering`): the report of residues whose sequential
//! number differs from the number written in the structure file.

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `RenumberedResidue` is a residue as written in the structure file: its
/// name, chain ID, and residue sequence number as written (with the
/// insertion code), each trimmed and possibly empty, with its sequential
/// number.
#[derive(Debug,Clone,PartialEq)]
pub struct RenumberedResidue{
  pub name: String,
  pub chain_id: String,
  pub written_number: String,
  pub sequential_number: u32,
}

impl RenumberedResidue{
  //----------------------------------------------------------------------------
  // This function returns the residue as text for messages, such as
  // `residue "SOL" 1502 of chain "A"`.
  fn description(&self) -> String{
    let number = if self.written_number.is_empty(){
      "without a number".to_string()
    }else{
      self.written_number.clone()
    };
    let mut description = format!("residue \"{}\" {}", self.name, number);
    if !self.chain_id.is_empty(){
      description.push_str(&format!(" of chain \"{}\"", self.chain_id));
    }
    description
  }
}

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `ResidueRenumbering` counts the residues of a structure file that were
/// numbered in file order, and those whose sequential number differs from
/// the number of the file, which `require.residue_numbers` would select
/// under `structure.residue_numbers = "file"`.
#[derive(Debug,Clone,Default,PartialEq)]
pub struct ResidueRenumbering{
  pub n_residues: usize,
  pub n_differing: usize,
  /// The first residue whose number differs.
  pub first_differing: Option<RenumberedResidue>,
}

impl ResidueRenumbering{
  //----------------------------------------------------------------------------
  /// This function counts the residue `residue`, whose number in the file,
  /// read as under `structure.residue_numbers = "file"`, is `file_number`
  /// (`None` if it is blank or not a non-negative decimal number); the
  /// residue differs if that is not its sequential number.
  pub fn add(&mut self, residue: RenumberedResidue, file_number: Option<u32>){
    self.n_residues += 1;
    if file_number == Some(residue.sequential_number){
      return;
    }
    self.n_differing += 1;
    if self.first_differing.is_none(){
      self.first_differing = Some(residue);
    }
  }
  //----------------------------------------------------------------------------
  /// This function returns a message about the residues of `filename` whose
  /// sequential number differs from their number in the file, or `None` if
  /// there are none.
  pub fn message(&self, filename: &str) -> Option<String>{
    let first = self.first_differing.as_ref()?;
    Some(format!("The residues of \"{}\" are numbered in file order \
(structure.residue_numbers = \"sequential\"): {} of {} residues have another \
number than in the file, the first {}, which is number {}. \
require.residue_numbers and bonded_to.residue_numbers select by the numbers \
in file order.", filename, self.n_differing, self.n_residues,
      first.description(), first.sequential_number))
  }
}

//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
#[cfg(test)]
mod tests{
  use super::*;

  //----------------------------------------------------------------------------
  fn residue(name: &str, chain_id: &str, written_number: &str,
      sequential_number: u32) -> RenumberedResidue
  {
    RenumberedResidue{name: name.to_string(), chain_id: chain_id.to_string(),
      written_number: written_number.to_string(), sequential_number}
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_residue_renumbering(){
    let mut renumbering = ResidueRenumbering::default();
    renumbering.add(residue("TEM", "A", "1", 1), Some(1));
    assert_eq!(renumbering.message("a.pdb"), None);

    renumbering.add(residue("SOL", "", "1502", 2), Some(1502));
    renumbering.add(residue("GOL", "B", "", 3), None);
    assert_eq!(renumbering.n_residues, 3);
    assert_eq!(renumbering.n_differing, 2);
    assert_eq!(renumbering.message("a.pdb").unwrap(),
      "The residues of \"a.pdb\" are numbered in file order \
(structure.residue_numbers = \"sequential\"): 2 of 3 residues have another \
number than in the file, the first residue \"SOL\" 1502, which is number 2. \
require.residue_numbers and bonded_to.residue_numbers select by the numbers \
in file order.");

    assert_eq!(residue("GOL", "B", "", 3).description(),
        "residue \"GOL\" without a number of chain \"B\"");
  }
}
