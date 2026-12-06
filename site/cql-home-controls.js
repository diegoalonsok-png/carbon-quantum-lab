/* Theme choice is stored locally; language is always an explicit URL choice. */
(function(){
  "use strict";
  var root=document.documentElement, key="cql-home-theme";
  function apply(theme){
    theme=theme==="dark"?"dark":"light";
    root.setAttribute("data-cql-theme",theme);
    document.querySelectorAll("[data-cql-theme-choice]").forEach(function(button){
      button.setAttribute("aria-pressed",String(button.getAttribute("data-cql-theme-choice")===theme));
    });
  }
  var theme="light";
  try{theme=localStorage.getItem(key)||"light";}catch(e){}
  root.classList.add("js");
  apply(theme);
  document.addEventListener("DOMContentLoaded",function(){
    apply(root.getAttribute("data-cql-theme"));
    document.querySelectorAll("[data-cql-theme-choice]").forEach(function(button){
      button.addEventListener("click",function(){
        var selected=button.getAttribute("data-cql-theme-choice");
        apply(selected);
        try{localStorage.setItem(key,selected);}catch(e){}
      });
    });
  });
}());
