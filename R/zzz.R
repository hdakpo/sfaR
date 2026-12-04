sfaRStartupMessage <- function() {
  version <- as.character(utils::packageVersion("sfaR"))
  msg <- c(
    paste0(
      "           ****           *******  
          /**/           /**////** 
  ****** ******  ******  /**   /** 
 **//// ///**/  //////** /*******  
//*****   /**    ******* /**///**  
 /////**  /**   **////** /**  //** 
 ******   /**  //********/**   //**
//////    //    //////// //     //    version ",
      version
    ),
    "\n\n* Please cite the 'sfaR' package as:\n",
    paste0(
      "  Dakpo KH., Desjeux Y., Henningsen A. and Latruffe L. ",
      "sfaR: Stochastic Frontier Analysis Routines.\n\n"
    ),
    "See also: citation(\"sfaR\")\n\n",
    "* Questions, suggestions or bug reports: contact the authors or visit:",
    "  https://github.com/hdakpo/sfaR/issues"
  )
  return(msg)
}

.onAttach <- function(lib, pkg) {
  msg <- sfaRStartupMessage()
  
  packageStartupMessage(msg)
  invisible()
}
